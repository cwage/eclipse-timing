"""Remeasure deep eclipses from two TESS brightness reductions without importing a clock."""

import argparse
from pathlib import Path

import numpy as np
import pandas as pd
from astropy.timeseries import BoxLeastSquares

from .core import DAY, DERIVED, PRIMARY, RESULTS, write_csv
from .early import Shape, anchor, dips, learn, photometry
from .free_kepler import MAX_E, solve_grid
from .free_period import GRID, sample, search


def box_clock(curves):
    first = [curves[s] for s in sorted(curves)[:2]]
    t, y = [np.concatenate(parts) for parts in zip(*first, strict=True)]
    trials = BoxLeastSquares(t, y).power(
        1 / np.linspace(1 / 3, 4, 45001), [0.025, 0.05, 0.075, 0.1], oversample=12
    )
    j = np.argmax(trials.power)
    return float(trials.period[j]), float(trials.transit_time[j])


def measure_light(curves):
    period, epoch = box_clock(curves)
    shapes, local = [], []
    for sector, (t, y) in curves.items():
        zero = anchor(t, y, period)
        form = learn(t, y, period, zero)
        shapes.append(dict(sector=sector, **form))
        local.append((sector, zero + form["center"] * period))
    shapes = pd.DataFrame(shapes)
    shape = Shape("trapezoid", shapes.flat.median(), shapes.edge.median())
    events = []
    for sector, zero in local:
        t, y = curves[sector]
        for k, dip in dips(t, y, period, zero, shape):
            shift = dip.measure()
            mid = zero + (k + shift) * period
            cycle = (mid - epoch) / period
            events.append(
                dict(
                    sector=sector,
                    btjd=mid,
                    cycle=int(round(cycle)),
                    phase_error=cycle - round(cycle),
                    local_shift=shift,
                    samples=len(dip.y),
                )
            )
    q = pd.DataFrame(events)
    if (
        q.sector.nunique() != len(curves)
        or q.cycle.duplicated().any()
        or q.phase_error.abs().max() >= 0.4
    ):
        raise ValueError("The provisional short period did not connect all the visits")
    slope, intercept = np.polyfit(q.cycle, q.btjd, 1)
    q["offset_s"] = (q.btjd - intercept - q.cycle * slope) * DAY
    return q, dict(
        box_days=period,
        epoch=epoch,
        linear_days=slope,
        epoch_fit=intercept,
        flat=shape.flat,
        edge=shape.edge,
        max_phase=q.phase_error.abs().max(),
        max_shift=q.local_shift.abs().max(),
        shape_bounds=shapes.bound.sum(),
    )


def extract():
    with (
        np.load(DERIVED / "curves.npz", allow_pickle=False) as a,
        np.load(DERIVED / "pipeline.npz", allow_pickle=False) as b,
        np.load(DERIVED / "qlp.npz", allow_pickle=False) as q,
    ):
        for tic in PRIMARY:
            sectors = sorted(int(k.split("_s")[1]) for k in a if k.startswith(f"t{tic}_s"))
            for source in ("aperture", "pipeline"):
                curves = {s: photometry(tic, s, source, a, b, q) for s in sectors}
                events, info = measure_light(curves)
                yield events.assign(tic=tic, source=source), dict(tic=tic, source=source, **info)


def analyze(events):
    tic = events.tic.iloc[0]
    d = sample(events, tic)
    peaks, _ = search(d)
    _, ellipses, failures = next(
        solve_grid(d, GRID[::10], np.array([0.15, 0.30, 0.45, 0.60, MAX_E]), 20)
    )
    alt = next(x for x in ellipses[1:] if abs(x["period_d"] / ellipses[0]["period_d"] - 1) > 0.10)
    return dict(
        n=len(d),
        period_d=peaks[0]["period_d"],
        rms_s=peaks[0]["rms_s"],
        second_d=peaks[1]["period_d"],
        second_s=peaks[1]["rms_s"],
        ellipse_d=ellipses[0]["period_d"],
        ellipse_s=ellipses[0]["rms_s"],
        ecc=ellipses[0]["ecc"],
        alt_d=alt["period_d"],
        alt_s=alt["rms_s"],
        failed_seeds=failures,
    )


def run(out):
    inputs, rows = [], []
    for events, info in extract():
        inputs.append(events)
        print(info, flush=True)
        row = dict(**info, **analyze(events))
        print("Circular, eccentric", row["period_d"], row["ellipse_d"], row["ecc"], flush=True)
        rows.append(row)
    write_csv(pd.concat(inputs, ignore_index=True), out / "free-period-midpoints.csv")
    write_csv(pd.DataFrame(rows), out / "free-period-light.csv")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=RESULTS)
    run(parser.parse_args().out)
