"""Timing, flux and same-detector controls for the July 2017 excess on EPIC 248817572."""

import argparse
from pathlib import Path

import numpy as np
import pandas as pd
from astropy.coordinates import SkyCoord
from astropy.time import Time
from scipy.interpolate import CubicSpline

from .core import BJD0, DAY, DERIVED, RESULTS, C, table, targets, write_csv
from .hi_fetch import TIC
from .hi_flash_data import PEAK
from .hi_k2 import CADENCE, ZERO, read
from .hi_k2_test import flatten
from .hi_wave import harmonics, robust

WINDOW = np.arange(-1, 10)


def detector(data):
    with np.load(DERIVED / "hi-k2-detector.npz", allow_pickle=False) as z:
        if z["counts"].shape != (len(data["t"]), 13, 13) or not np.array_equal(
            z["cadence"], data["cadenceno"]
        ):
            raise ValueError("Changed K2 target frame geometry")
        return dict(z)


def timing(data, extra):
    """Test the conversion from telemetry UTC to BKJD using Kepler's own position."""
    h = table("hi-k2-header", DERIVED).iloc[0]
    vectors = table("hi-k2-vectors", DERIVED)
    xyz = CubicSpline(
        vectors.jd_tdb.to_numpy() - BJD0, vectors.iloc[:, 1:].to_numpy(), extrapolate=False
    )
    direction = SkyCoord(h.ra, h.dec, unit="deg").cartesian.xyz.value
    t = data["t"]
    corr = extra["timecorr"]
    raw = t - corr
    rec = Time(raw + BJD0, format="jd", scale="utc")
    tdb = (rec.tdb.jd1 - rec.utc.jd1 + rec.tdb.jd2 - rec.utc.jd2) * DAY
    readout = 0.25 + 0.62 * (5 - h.slice)
    pos = xyz(raw + tdb / DAY)
    light = pos @ direction / C
    test = corr * DAY - tdb - light + readout
    start = Time(h.start_bkjd + ZERO - h.first_correction, format="jd", scale="utc")
    stop = Time(h.end_bkjd + ZERO - h.last_correction, format="jd", scale="utc")
    if max(abs((start - Time(h.obs)).sec), abs((stop - Time(h.stop)).sec)) > 0.1:
        raise ValueError("Header calendar date does not match uncorrected timestamps")
    if not np.isfinite(test).all() or np.max(abs(test)) > 0.1:
        raise ValueError("Inconsistent UTC / barycentric timing")
    date = Time(t + BJD0 - light / DAY, format="jd", scale="tdb").utc
    return pd.DataFrame(
        dict(
            cadence=data["cadenceno"].astype(int),
            btjd=t,
            utc_approx=date.isot,
            reported_utc=rec.isot,
            clock_s=tdb,
            correction_s=corr * DAY,
            readout_s=readout,
            jpl_s=light,
            discrepancy_s=test,
        )
    )


def steps(cadence, flux):
    """Mean of peak and next minus mean two and three exposures earlier."""
    v = pd.Series(flux, index=cadence)
    index = np.asarray(cadence)
    return (
        v
        + v.reindex(index + 1).to_numpy()
        - v.reindex(index - 2).to_numpy()
        - v.reindex(index - 3).to_numpy()
    ) * 0.5


def control_check(data, extra):
    d = table("hi-k2-controls", DERIVED)
    out = []
    for epic, g in d.groupby("epic"):
        v = g[(g.quality == 0) & np.isfinite(g.flux)]
        rise = steps(v.cadence.to_numpy(), v.flux.to_numpy())
        med = v.flux.median()
        current = v.set_index("cadence").flux
        single = 100 * (current.loc[PEAK] / current.loc[PEAK - 1] - 1)
        out.append(
            dict(
                epic=epic,
                sample="bright" if g.mag.iloc[0] <= 14.5 else "faint",
                arcmin=g.arcmin.iloc[0],
                mag=g.mag.iloc[0],
                channel=g.channel.iloc[0],
                median=med,
                single_step_pct=single,
                step_counts=rise.loc[PEAK],
                step_pct=100 * rise.loc[PEAK] / med,
                max_step_pct=100 * rise.max() / med,
                n_steps=rise.count(),
            )
        )
    mask = data["mask"]
    x = data["cadenceno"].astype(int)
    check = []
    for label, v in (
        ("SAP", data["flux"]),
        ("sky", extra["sky"][:, mask].astype(float).sum(1)),
        ("counts", extra["counts"][:, mask].astype(float).sum(1)),
        ("all pixels", data["pixels"][:, data["allpix"]].astype(float).sum(1)),
    ):
        step = steps(x, v).dropna()
        outside = step[abs(step.index - PEAK) > 12]
        check.append(
            dict(
                series=label,
                n=len(v),
                n_steps=len(step),
                single_step_pct=100 * (v[x == PEAK].item() / v[x == PEAK - 1].item() - 1),
                peak=step.loc[PEAK],
                peak_pct=100 * step.loc[PEAK] / np.median(v),
                median=np.median(v),
                rank=1 + sum(step > step.loc[PEAK]),
                max_other=outside.max(),
                other_cadence=outside.idxmax(),
            )
        )
    return pd.DataFrame(out), pd.DataFrame(check)


def adjacent(t, y, at, period, j):
    goal = at + j * period
    hi = np.searchsorted(t, goal)
    if hi.min() == 0 or hi.max() >= len(t):
        raise ValueError("Invalid interpolation bounds")
    span = t[hi] - t[hi - 1]
    f = np.interp(goal, t, y)
    f[span > 2.5 * CADENCE] = np.nan
    return f


def background(o, t, cad, y):
    """Same-phase reference and alternative local extrapolations, one per time series."""
    i = np.flatnonzero(abs(cad - PEAK) <= 16)
    at = t[i]
    refs = {j: adjacent(t, y, at, o.inner_days, j) for j in (-2, -1, 1, 2)}
    a = (refs[1] + refs[-1]) / 2
    b = (refs[2] + refs[-2]) / 2
    models = {"adjacent": a, "two_away": b, "four_orbits": (a + b) / 2}
    peak = t[cad == PEAK].item()
    d = (t - peak) / o.inner_days
    q = (t - o.epoch_btjd) / o.inner_days
    clean = ((cad < PEAK - 1) | (cad > PEAK + 9)) & (abs(q - 0.5 * np.rint(q * 2)) > 0.06)
    for n in (2, 3, 4):
        use = clean & (abs(d) < 0.49)
        if n == 4 and np.linalg.cond(harmonics(d[use], n)) > 50:
            continue
        beta = robust(harmonics(d[use], n), y[use])
        models["wave" + str(n)] = harmonics(d[i], n) @ beta
    for right in [5, 8]:
        ok = ((cad < PEAK - 1) | (cad >= PEAK + right)) & (abs(cad - PEAK) <= 12)
        z = np.polynomial.Polynomial.fit(cad[ok] - PEAK, y[ok], deg=3)
        models["local" + str(right)] = z(cad[i] - PEAK)
    return i, models, refs


def photometry(data, extra, times):
    o = targets().loc[TIC]
    t = data["t"]
    cad = data["cadenceno"].astype(int)
    peak = np.flatnonzero(cad == PEAK).item()
    raw = data["flux"]
    roll = flatten(o, t, raw, data["motion"])
    pix = data["pixels"].astype(float)
    m = data["mask"]
    f = extra["counts"][:, m].astype(float).sum(1)
    b = extra["sky"][:, m].astype(float).sum(1)
    rows = []
    history = []
    for name, y in [
        ("sap", raw),
        ("roll", roll),
        ("all", pix[:, data["allpix"]].sum(1)),
        ("raw", f),
        ("background", b),
    ]:
        i, models, refs = background(o, t, cad, y)
        use = cad[i] - PEAK
        loc = np.flatnonzero(use == 0).item()
        if not np.array_equal(use[np.isin(use, WINDOW)], WINDOW):
            raise ValueError("Missing brightening cadence")
        for how, base in models.items():
            delta = y[i] - base
            frac = delta / base
            record = dict(
                series=name,
                method=how,
                peak_level=y[peak],
                baseline=base[loc],
                excess=delta[loc],
                excess_pct=100 * frac[loc],
                second_pct=100 * frac[loc + 1],
                next_pct=100 * frac[loc + 2],
                fourth_pct=100 * frac[loc + 3],
            )
            for last in (3, 5, 9):
                chosen = (use >= -1) & (use <= last)
                record[f"equivalent_to_{last}_s"] = np.sum(frac[chosen]) * CADENCE * DAY
            rows.append(record)
            history.append(
                times.iloc[i].assign(
                    series=name,
                    method=how,
                    relative=use,
                    phase=((t[i] - o.epoch_btjd) / o.inner_days) % 1,
                    measured=y[i],
                    previous=refs[-1],
                    following=refs[1],
                    baseline=base,
                    excess_pct=100 * frac,
                )
            )
    return pd.DataFrame(rows), pd.concat(history, ignore_index=True)


def run(folder):
    data = read()
    extra = detector(data)
    times = timing(data, extra)
    control, fast = control_check(data, extra)
    estimates, history = photometry(data, extra, times)
    print(times[times.cadence == PEAK].to_string(index=False))
    print(control.groupby("sample").step_pct.agg(["count", "min", "median", "max"]).round(3))
    print(fast.round(3).to_string(index=False))
    print(estimates[estimates.series == "sap"].round(3).to_string(index=False))
    for key, d in [
        ("clock", times),
        ("controls", control),
        ("steps", fast),
        ("flux", estimates),
        ("history", history),
    ]:
        write_csv(d, folder / ("hi-flash-" + key + ".csv"))


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out", type=Path, default=RESULTS)
    run(p.parse_args().out)
