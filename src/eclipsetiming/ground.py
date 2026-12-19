"""Compare previously fixed predictions against earlier light curves."""

import argparse
from pathlib import Path

import numpy as np
import pandas as pd
from astropy.coordinates import SkyCoord, get_body_barycentric
from astropy.io import fits
from astropy.time import Time

from .core import BJD0, DAY, DERIVED, RAW, RESULTS, C, table, targets, write_csv
from .orbit import design, solve
from .predictions import fits as clocks
from .spectra import btjd, product


def bjd(hjd, o):
    """HJD UTC to BJD TDB, neglecting sub-second terms."""
    t = Time(hjd, format="jd", scale="utc").tdb
    sun = get_body_barycentric("sun", t).xyz.to_value("km")
    star = SkyCoord(o.ra, o.dec, unit="deg").cartesian.xyz.value
    return t.jd - BJD0 + (star @ sun) / (C * DAY)


def clean(o, hjd, y, err, cameras, source):
    d = pd.DataFrame(dict(tic=o.name, source=source, camera=cameras, hjd=hjd, mag=y, err=err))
    d = d[np.isfinite(d.mag) & (d.err > 0) & (d.err < 0.04) & np.isfinite(d.hjd)].copy()
    d["dmag"] = d.mag - d.groupby("camera").mag.transform("median")
    d = d[abs(d.dmag) < 0.18].copy()
    if len(d):
        d["btjd"] = bjd(d.hjd.to_numpy(), o)
    return d.sort_values("hjd")


def wasp(o, raw=False):
    key = "FLUX2" if raw else "TAMFLUX2"
    with fits.open(RAW / "wasp-135422623.fits") as h:
        if h[0].header["OBJNAME"] != "1SWASP J122814.84-413932.9":
            raise ValueError("Unexpected WASP object")
        d = h[1].data
        flux = d[key].astype(float)
        err = d[key + "_ERR"].astype(float)
        hjd = h[0].header["JD_REF"] + d["TMID"].astype(float) / DAY
        camera = [c[:3] for c in d["IMAGEID"]]
    flux[flux <= 0] = np.nan
    return clean(
        o, hjd, 15 - 2.5 * np.log10(flux), 1.08574 * err / flux, camera, "WASP_raw" if raw else "WASP"
    )


def asas(o, file="asas3-360951739.txt", designation="124628-7642.4"):
    data = []
    name = field = ""
    for line in (RAW / file).read_text().splitlines():
        if line.startswith("#dataset="):
            field = line.split()[-1]
        if line.startswith("#desig="):
            name = line.split()[1]
        if line.startswith("#") or not line.strip() or name != designation:
            continue
        a = line.split()
        if a[11] in ("A", "B") and 8 < float(a[1]) < 15:
            data.append((float(a[0]) + 2450000, float(a[1]), float(a[6]), field))
    if not data:
        raise ValueError(f"No usable ASAS-3 photometry for {designation}")
    dates, mags, errors, fields = zip(*data, strict=True)
    return clean(o, dates, mags, errors, fields, "ASAS3")


def gaia_phot(o):
    d = pd.DataFrame(product(o, "PHOTOMETRY"))
    f = pd.to_numeric(d.g_flux, errors="coerce")
    use = f > 0
    t = btjd(d.loc[use, "g_obs_time"].astype(float))
    x = pd.DataFrame(dict(tic=o.name, source="Gaia_G", btjd=t, flux=f[use])).sort_values("btjd")
    z = x.groupby((x.btjd.diff() * DAY > 1).cumsum()).agg(btjd=("btjd", "mean"), flux=("flux", "mean"))
    return z.assign(tic=o.name, source="Gaia_G", dmag=-2.5 * np.log10(z.flux / z.flux.median()))


def sky_patrol(tic, starid):
    data = pd.read_csv(RAW / f"asas-sn-{starid}.csv", comment="#")
    ok = ((data.quality & 0x617) == 0) & (data.detected == 1) & (data.mag_err < 0.04)
    for band in ("V", "g"):
        d = data.loc[ok & (data.band == band)].sort_values("bjd").copy()
        d["dmag"] = d.mag - d.groupby(["camera", "field"]).mag.transform("median")
        d = d[abs(d.dmag) < max(0.18, 5 * d.dmag.abs().median())]
        if len(d):
            visits = d.groupby((d.bjd.diff() > 0.015).cumsum())[["bjd", "dmag"]].median()
            yield visits.assign(tic=tic, source="ASAS-SN_" + band, btjd=visits.bjd - BJD0)[
                ["tic", "source", "btjd", "dmag"]
            ]


def assemble(folder):
    stars = targets()
    for tic, aid in [(360951739, 120943015), (289095474, 10277017)]:
        reference = table(f"asassn-{tic}")
        for series in sky_patrol(tic, aid):
            band = series.source.iloc[0][-1]
            earlier = reference[reference.band == band].sort_values("btjd")
            cols = ["btjd", "dmag"]
            if len(earlier) != len(series) or not np.allclose(
                earlier[cols], series[cols], rtol=0, atol=1.0e-8
            ):
                raise ValueError(f"Changed Sky Patrol data for {tic} in {band}")
    frames = [wasp(stars.loc[135422623]), wasp(stars.loc[135422623], True), asas(stars.loc[360951739])]
    frames.extend(gaia_phot(o) for _, o in stars.iterrows())
    write_csv(pd.concat(frames, ignore_index=True), folder / "archive-photometry.csv")
    extra = [
        asas(stars.loc[135422623], "asas3-122815-4139.6.txt", "122815-4139.5"),
        asas(stars.loc[350100733], "asas3-102516+1106.1.txt", "102516+1106.1"),
        *sky_patrol(135422623, 150131227),
        *sky_patrol(350100733, 58632848),
    ]
    write_csv(pd.concat(extra, ignore_index=True), folder / "other-photometry.csv")


def regressors(phase, sigma):
    x = phase - np.rint(phase)
    waves = [f(2 * np.pi * k * x) for k in (1, 2) for f in (np.sin, np.cos)]
    return np.column_stack(
        [
            np.ones_like(x),
            *waves,
            np.exp(-0.5 * (x / sigma) ** 2),
            np.exp(-0.5 * ((abs(x) - 0.5) / sigma) ** 2),
        ]
    )


def predict_phases(o, t, events):
    n = (t - o.epoch_btjd) / o.inner_days
    linear, orbit = clocks(o, events)
    a = design(o, n)
    return [n - a[:, : len(x)] @ x / (DAY * o.inner_days) for x in (linear, orbit)]


def evaluate(o, d, events, interval=14):
    t, y = d.btjd.to_numpy(), d.dmag.to_numpy()
    phases = predict_phases(o, t, events)
    keys, idx = np.unique(np.floor(t / interval), return_inverse=True)
    n = len(keys)
    rng = np.random.default_rng(190128)
    w = rng.multinomial(n, np.full(n, 1 / n), size=3000)
    squared = []
    for q in phases:
        a = regressors(q, o.sigma_phase)
        b = solve(a, y)
        squared.append((y - a @ b) ** 2)
    gain = 100 * (1 - squared[1].sum() / squared[0].sum())
    score = 100 * (w @ np.bincount(idx, squared[0] - squared[1])) / (w @ np.bincount(idx, squared[0]))
    xx, xy = np.zeros((n, 7, 7)), np.zeros((n, 7))
    np.add.at(xx, idx, a[:, :, None] * a[:, None, :])
    np.add.at(xy, idx, a * y[:, None])
    design_draw = (w @ xx.reshape(n, -1)).reshape(-1, 7, 7)
    good = np.linalg.cond(design_draw) < 1.0e9
    draws = np.linalg.solve(design_draw[good], (w @ xy)[good, :, None])
    depths = 100 * (1 - 10 ** (-0.4 * draws[:, -2, 0]))
    low, high = np.quantile(score, [0.025, 0.975])
    lo, hi = np.quantile(depths, [0.025, 0.975]) if len(depths) else (np.nan, np.nan)
    near = np.abs(q - np.rint(q)) < o.sigma_phase
    return dict(
        tic=o.name,
        source=d.source.iloc[0],
        visits=len(t),
        blocks=n,
        block_days=interval,
        near_primary=int(near.sum()),
        near_nights=len(np.unique(np.floor(t[near]))),
        min_btjd=t.min(),
        max_btjd=t.max(),
        depth_pct=100 * (1 - 10 ** (-0.4 * b[-2])),
        depth_lo=lo,
        depth_hi=hi,
        depth_draws=len(depths),
        gain_pct=gain,
        gain_lo=low,
        gain_hi=high,
    )


def run(folder):
    stars = targets()
    data = table("archive-photometry", DERIVED)
    events = table("events", DERIVED)
    rows = []
    for (tic, source), d in data.groupby(["tic", "source"]):
        if source == "Gaia_G":
            continue
        for interval in (14, 1):
            rows.append(evaluate(stars.loc[tic], d, events, interval))
    checks = []
    for (tic, _source), d in table("other-photometry", DERIVED).groupby(["tic", "source"]):
        if len(d) >= 25:
            rows.append(evaluate(stars.loc[tic], d, events))
    for tic in [360951739, 289095474]:
        for band, d in table(f"asassn-{tic}").groupby("band"):
            rows.append(evaluate(stars.loc[tic], d.assign(source="ASAS-SN_" + band), events))
        g = data[(data.tic == tic) & (data.source == "Gaia_G")]
        o = stars.loc[tic]
        q0, q = predict_phases(o, g.btjd.to_numpy(), events)
        for a, b, (_, r) in zip(q0, q, g.iterrows(), strict=True):
            checks.append(
                dict(
                    tic=tic,
                    btjd=r.btjd,
                    linear_phase=a - round(a),
                    orbit_phase=b - round(b),
                    width=o.sigma_phase,
                    flux_pct=100 * (10 ** (-0.4 * r.dmag) - 1),
                )
            )
    print(pd.DataFrame(rows).round(4).to_string(index=False))
    write_csv(pd.DataFrame(rows), folder / "ground.csv")
    write_csv(pd.DataFrame(checks), folder / "gaia-light.csv")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--prepare", action="store_true")
    parser.add_argument("--out", type=Path, default=RESULTS)
    args = parser.parse_args()
    if args.prepare:
        assemble(DERIVED)
    else:
        run(args.out)
