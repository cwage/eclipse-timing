"""Inject trapezoids at quadrature in the real TESS time series and recover with Gaussians."""

import argparse
from pathlib import Path

import numpy as np
import pandas as pd

from .core import DAY, DERIVED, PRIMARY, RESULTS, table, targets, write_csv
from .orbit import design, rms, solve, summaries
from .predictions import fits
from .tess import fit_window, windows
from .timing import groups, trapezoid, validate


def trial(o, sector, curve, depth, shift, b):
    ref = o.copy()
    ref.epoch_btjd += shift * o.inner_days
    t, y = curve[:, :2].T
    time_per_cycle = DAY * o.inner_days
    width = np.median(np.diff(t)) / o.inner_days
    y = y / np.median(y) - 1
    flat = 0.004
    edge = np.sqrt(8 * np.log(2)) * o.sigma_phase - 2 * flat
    candidates = [(k, i, u) for k, i, u in windows(ref, t) if k % 1 == 0]
    true_n = np.array([r[0] + shift for r in candidates])
    model = design(o, true_n) @ b
    for sign in (0.0, 1.0, -1.0):
        for (cycle, i, x), signal in zip(candidates, sign * model, strict=True):
            injected = y[i] - depth / 100 * trapezoid(x - signal / time_per_cycle, flat, edge, width)
            pos, amplitude, _, _ = fit_window(x, injected, o.sigma_phase, width)
            yield dict(
                tic=o.name,
                sector=sector,
                quarter=shift,
                cycle=cycle + shift,
                sign=sign,
                expected_s=signal,
                offset_s=pos * time_per_cycle,
                depth_pct=100 * amplitude,
                error_s=pos * time_per_cycle - signal,
                boundary=abs(pos) > 0.01999,
            )


def run(folder):
    events = table("events", DERIVED)
    stars = targets()
    output = []
    with np.load(DERIVED / "curves.npz", allow_pickle=False) as arrays:
        for tic in PRIMARY:
            o = stars.loc[tic]
            s = summaries(events, tic)
            _, b = fits(o, events)
            for sec in s.index:
                curve = arrays[f"t{tic}_s{sec}"]
                for shift in (-0.25, 0.25):
                    output.extend(trial(o, sec, curve, s.depth.loc[sec], shift, b))
    points = pd.DataFrame(output)
    results = []
    for (tic, shift, sign), d in points.groupby(["tic", "quarter", "sign"]):
        o = stars.loc[tic]
        _, b = fits(o, events)
        sectors = (
            d.groupby("sector")[["cycle", "expected_s", "offset_s", "error_s"]]
            .median()
            .sort_values("cycle")
        )
        x = design(o, sectors.cycle)
        g = groups(o, sectors.cycle.to_numpy())
        y = sectors.offset_s.to_numpy()
        results.append(
            dict(
                tic=tic,
                quarter=shift,
                sign=sign,
                n=len(d),
                bounded=d.boundary.sum(),
                sectors=len(sectors),
                true_A=sign * b[2],
                recovered_A=solve(x, y)[2],
                event_mae_s=d.error_s.abs().median(),
                sector_rms_s=rms(sectors.error_s),
                cv_fixed_s=rms(validate(x[:, :2], y, g)),
                cv_orbit_s=rms(validate(x, y, g)),
            )
        )
    report = pd.DataFrame(results)
    print(report.round(3).to_string(index=False))
    write_csv(report, folder / "injections.csv")
    write_csv(points, folder / "artificial-events.csv")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=RESULTS)
    run(parser.parse_args().out)
