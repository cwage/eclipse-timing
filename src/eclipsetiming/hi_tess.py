"""Locate the light lost in TESS using fixed windows, and time the half-depth crossings."""

import argparse
from pathlib import Path

import numpy as np
import pandas as pd
from astropy.coordinates import SkyCoord
from astropy.io import fits
from astropy.wcs import WCS

from .core import DAY, DERIVED, RESULTS, cutout, table, targets, write_csv
from .hi_archive import save_arrays
from .hi_constant import minimum_tolerance
from .hi_fetch import TIC
from .hi_first import FIRST, series
from .tess import centroid, extract

SECTORS = (45, 46, 72)


def archive(folder):
    o = targets().loc[TIC]
    payload = {}
    for sector in SECTORS:
        h = fits.getheader(cutout(TIC, sector), 2)
        if h["NAXIS1"] != 13 or h["NAXIS2"] != 13:
            raise ValueError("Unexpected TESS frame geometry")
        _, d = extract(TIC, sector, o)
        if d is None:
            raise ValueError(f"Target off detector in sector {sector}")
        use = d.use[:, 0]
        x = d.t[use]
        pix = d.pixels[use].astype("<f4")
        with np.load(DERIVED / "curves.npz", allow_pickle=False) as z:
            counts = z[f"t{TIC}_s{sector}"]
            if not np.array_equal(x, counts[:, 0]) or not np.allclose(
                pix[:, d.aperture].astype(float).sum(axis=1), counts[:, 1], rtol=1e-6
            ):
                raise ValueError("TESS time or flux mismatch")
        payload[f"f{sector}"] = pix
        payload[f"w{sector}"] = d.wcs.to_header_string()
        payload[f"m{sector}"] = d.aperture
    save_arrays(folder / "hi-tess-pixels.npz", **payload)


def exposures(o, t, phase):
    cycles = (t - o.epoch_btjd) / o.inner_days - phase
    n = np.rint(cycles).astype(int)
    delta = (cycles - n) * o.inner_days * DAY
    cadence = np.median(np.diff(t)) * DAY
    for j in np.unique(n):
        keep = np.flatnonzero((n == j) & (abs(delta) <= 9600))
        dt = delta[keep]
        if len(dt) < 12 or dt.min() > -7800 or dt.max() < 7800 or np.max(np.diff(dt)) > 1.6 * cadence:
            continue
        yield j, keep, dt


def image_drop(pix, dt):
    """Average ±20 minutes and compare with symmetric intervals 80 to 140 minutes away."""
    mid = abs(dt) <= 1200
    before = (dt >= -8400) & (dt <= -4800)
    after = (dt >= 4800) & (dt <= 8400)
    if min(mid.sum(), before.sum(), after.sum()) < 2:
        raise ValueError("Undersampled primary")
    weight = (dt[mid].mean() - dt[before].mean()) / (dt[after].mean() - dt[before].mean())
    base = (1 - weight) * pix[before].mean(0) + weight * pix[after].mean(0)
    return base, base - pix[mid].mean(0)


def midpoint(t, y, degree=2):
    """Midpoint of ingress and egress at half the observed depth."""
    outside = abs(t) >= 4800
    trend = np.polynomial.Polynomial.fit(t[outside], y[outside], degree)
    loss = 1 - y / trend(t)
    j = int(np.argmax(loss))
    peak = loss[j]
    if peak < 0.008 or abs(t[j]) > 1900:
        raise ValueError("No credible eclipse")
    mids = []
    widths = []
    for frac in [0.35, 0.50, 0.65]:
        low = loss < peak * frac
        left = np.flatnonzero(low[:j])[-1]
        r = j + np.flatnonzero(low[j:])[0]
        ingress = np.interp(peak * frac, loss[left : left + 2], t[left : left + 2])
        egress = np.interp(peak * frac, loss[[r, r - 1]], t[[r, r - 1]])
        mids.append(0.5 * (ingress + egress))
        widths.append(egress - ingress)
    return mids[1], np.median(mids), widths[1], peak


def location(o, wcs, base, delta, mask):
    a = centroid(base)
    b = centroid(delta)
    src = SkyCoord(o.ra, o.dec, unit="deg")
    x, y = wcs.world_to_pixel(src)
    offset = src.separation(wcs.pixel_to_world(*b)).arcsec
    return dict(
        x=x,
        y=y,
        peak_inside=bool(mask.ravel()[np.argmax(delta)]),
        x_loss=b[0],
        y_loss=b[1],
        separation_as=offset,
        from_bright_pixel_centroid=np.linalg.norm(b - a),
    )


def read(folder=DERIVED):
    with np.load(folder / "hi-tess-pixels.npz", allow_pickle=False) as z:
        for s in SECTORS:
            seq = z[f"f{s}"]
            if seq.shape[1:] != (13, 13):
                raise ValueError("Expected compact TESS apertures")
            with np.load(folder / "curves.npz", allow_pickle=False) as curves:
                t = curves[f"t{TIC}_s{s}"][:, 0]
            mask = z[f"m{s}"]
            wcs = WCS(fits.Header.fromstring(str(z[f"w{s}"])))
            yield s, t, seq, mask, wcs


def run(folder):
    o = targets().loc[TIC]
    stars = table("hi-stars", DERIVED)
    src = SkyCoord(o.ra, o.dec, unit="deg")
    distances = src.separation(SkyCoord(stars.ra, stars.dec, unit="deg")).arcsec
    print("Two STEREO neighbours (arcsec)", distances[1:3].round(2))
    events = []
    locations = []
    maps = []
    for s, t, seq, mask, wcs in read():
        for phase in [0.0, 0.25, 0.50, 0.75]:
            base = []
            missing = []
            for j, idx, dt in exposures(o, t, phase):
                pixels = seq[idx].astype(float)
                field, loss = image_drop(pixels, dt)
                base.append(field)
                missing.append(loss)
                if phase == 0:
                    flux = pixels[:, mask].sum(1)
                    mid, levels, duration, depth = midpoint(dt, flux)
                    straight = midpoint(dt, flux, 1)[0]
                    events.append(
                        dict(
                            sector=s,
                            cycle=j,
                            half_s=mid,
                            levels_s=levels,
                            linear_s=straight,
                            width_min=duration / 60,
                            depth_pct=100 * depth,
                        )
                    )
            ref = np.median(base, axis=0)
            drop = np.median(missing, axis=0)
            pct = 100 * drop[mask].sum() / ref[mask].sum()
            record = dict(
                sector=s,
                phase=phase,
                n=len(base),
                central_drop_pct=pct,
                neighbour_A_as=distances[1],
                neighbour_B_as=distances[2],
            )
            if phase in (0, 0.5):
                record.update(location(o, wcs, ref, drop, mask))
            locations.append(record)
            for y, x in np.ndindex(drop.shape):
                maps.append(
                    dict(sector=s, phase=phase, x=x, y=y, baseline=ref[y, x], missing=drop[y, x])
                )
    times = pd.DataFrame(events)
    mid = times.groupby("sector")[
        ["cycle", "half_s", "levels_s", "linear_s", "width_min", "depth_pct"]
    ].median()
    hist = table("hi-first", RESULTS).set_index("visit")
    old = np.array([np.median(series(v).phases["reference"]) for v in FIRST])
    d = hist[hist.method == "flux"].loc[list(FIRST)]
    for name in ["half_s", "levels_s", "linear_s"]:
        tol, _ = minimum_tolerance(
            mid.cycle.to_numpy(),
            mid[name].to_numpy(),
            old,
            d.lo_min.to_numpy() * 60,
            d.hi_min.to_numpy() * 60,
        )
        mid[name + "_required_tolerance"] = tol
    result = pd.DataFrame(locations)
    print(mid.round(2).to_string())
    print(
        result[
            ["sector", "phase", "n", "central_drop_pct", "separation_as", "from_bright_pixel_centroid"]
        ]
        .round(4)
        .to_string(index=False)
    )
    for tag, frame in [
        ("midpoints", times),
        ("half", mid.reset_index()),
        ("where", result),
        ("maps", pd.DataFrame(maps)),
    ]:
        write_csv(frame, folder / ("hi-tess-" + tag + ".csv"))


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--prepare", action="store_true")
    p.add_argument("--out", type=Path)
    args = p.parse_args()
    if args.prepare:
        archive(args.out or DERIVED)
    else:
        run(args.out or RESULTS)
