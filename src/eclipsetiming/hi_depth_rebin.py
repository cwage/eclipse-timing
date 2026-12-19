"""Compare early and late TESS data on the same half-hour integration grid."""

import argparse
from dataclasses import replace
from pathlib import Path

import numpy as np
import pandas as pd

from .core import DAY, DERIVED, RESULTS, table, write_csv
from .hi_depth import BASES, LA, data, integration, intervals
from .hi_depth_inject import templates
from .hi_depth_shape import fit


def group(v, n, offset):
    if not 0 <= offset < n:
        raise ValueError("Invalid grouping")
    if n == 1:
        return v
    # Restart after every gap and keep only complete equal-length groups.
    part = np.split(np.arange(len(v.t)), np.flatnonzero(np.diff(v.t) > 1.1 * v.dt) + 1)
    starts = [
        p[offset : offset + n * ((len(p) - offset) // n)].reshape(-1, n)
        for p in part
        if len(p) >= offset + n
    ]
    if not starts:
        raise ValueError("No complete groups")
    ix = np.concatenate(starts)
    if np.max(abs(np.diff(v.t[ix], axis=1) / v.dt - 1)) > 0.005:
        raise ValueError("Bin contains gaps")
    return replace(
        v,
        t=v.t[ix].mean(axis=1),
        phase=v.phase[ix].mean(axis=1),
        flux=v.flux[ix].mean(axis=1),
        dt=n * v.dt,
    )


def moment(events, period):
    """RMS radius of the lost light about conjunction, in seconds."""
    vals = []
    for e in events:
        area = np.sum(e.drop)
        # A box of width dt adds dt^2/12 to a distribution's second moment.
        if area <= 0:
            continue
        m2 = np.sum(e.x**2 * e.drop) / area - e.dt**2 / 12
        if m2 > 0:
            vals.append(np.sqrt(m2) * period * DAY)
    return np.median(vals) if vals else np.nan


def evaluate(v, base, ref):
    m = round(1800 / (v.dt * DAY))
    if abs(m * v.dt * DAY - 1800) > 0.01:
        raise ValueError("Unexpected native cadence")
    for offset in range(-1, m):
        a = group(v, m, offset) if offset >= 0 else v
        events = list(intervals(a, base))
        for phi in LA:
            e = [x for x in events if x.cycle % 1 == phi]
            tag = dict(
                tic=v.tic,
                sector=v.sector,
                phase=phi,
                baseline=base,
                offset=offset,
                native_s=v.dt * DAY,
                dt_s=a.dt * DAY,
                points=len(a.t),
            )
            if len(e) < 3:
                yield dict(**tag, n=len(e), edge=True)
                continue
            areas = np.array([integration(x, 2.65 * a.width, a.period) for x in e])
            shape = fit(e, ref[phi][0], a.period)
            yield dict(**tag, **shape, area_med=np.median(areas), rms_width_s=moment(e, a.period))


def run(out):
    ref = templates()
    records = []
    for rec in table("hi-depth-sectors", DERIVED).itertuples():
        v = next(data(rec, ["medium"]))
        for base in BASES:
            records.extend(evaluate(v, base, ref[v.tic]))
    d = pd.DataFrame(records)
    a = d[(d.offset >= 0) & (d.phase == 0) & (d.baseline == "local")]
    print(
        a.groupby(["tic", "sector"])[["depth", "fwhm_min", "area_med", "rms_width_s"]].median().round(3)
    )
    write_csv(d, out / "hi-depth-rebin.csv")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out", type=Path, default=RESULTS)
    run(p.parse_args().out)
