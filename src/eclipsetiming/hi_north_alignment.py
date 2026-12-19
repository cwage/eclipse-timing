"""Separate velocity zero-point and mixture assumptions from the predicted line separation."""

import argparse
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.optimize import nnls

from .core import RESULTS, table, write_csv
from .hi_north_data import load, locked_predictions
from .hi_north_test import data, expected, original
from .hi_rvs_shapes import predictions

GRID = np.arange(-80.0, 81.0, 2.0)


def versions(p):
    d = original(p)
    one = d[d.model == "one"].copy()
    main = d[d.model == "outer"].copy()
    omitted = p[(p["mask"] == "unflagged") & (p.model == "outer")].copy()
    yield "one", one
    yield "outer", main
    yield "omitted", omitted
    for label in ("valid", "trim"):
        yield label, p[(p["mask"] == label) & (p.model == "outer")].copy()
    q = table("hi-rvs-shapes", RESULTS)
    q = q[(q.obs == "unflagged") & (q.model == "outer")].copy()
    q["obs"] = "all"
    pred = pd.DataFrame(predictions(q))
    for mask, name in [("unflagged", "same27"), ("all", "all_on27")]:
        yield name, pred[pred["mask"] == mask]
    # Separate the velocity shift from the line shape and then change the gap only.
    several = ["lmjm", "arm"]
    main = main.sort_values(several).reset_index(drop=True)
    omitted = omitted.sort_values(several).reset_index(drop=True)
    if not main[several].equals(omitted[several]):
        raise ValueError("Prediction indices")
    trial = main.copy()
    for col in ["velocity1", "velocity2", "separation"]:
        trial[col] = omitted[col]
    yield "omitted_shifts", trial
    trial = main.copy()
    trial["separation"] = omitted.separation
    trial["velocity1"] = trial.velocity2 + trial.separation
    yield "omitted_gap", trial
    trial = main.copy()
    trial["velocity1"] = trial.velocity2
    trial["separation"] = 0.0
    yield "no_gap", trial


def score(y, x, cols):
    positive = max(y @ x, 0) / (x @ x)
    both, rss = nnls(cols, y)
    return positive**2 * (x @ x), y @ y - rss**2, both[0] / both.sum() if both.sum() else np.nan


def scan(pieces, q, delta):
    y, x, col = expected(pieces, q, delta=delta)
    return score(y, x, col)


def summarize(d, cols):
    for k, f in d.groupby(cols):
        meta = dict(zip(cols, k, strict=True))
        z = f[f.delta == 0].iloc[0]
        a = f.loc[f.gain.idxmax()]
        b = f.loc[f.free_gain.idxmax()]
        yield dict(
            **meta,
            gain=z.gain,
            free_gain=z.free_gain,
            zero_fraction=z.fraction,
            fitted_shift=a.delta,
            shift_gain=a.gain,
            flex_shift=b.delta,
            flex_gain=b.free_gain,
            flex_fraction=b.fraction,
        )


def compare(d):
    cols = ["sample", "limit", "name"]
    joined = d.groupby([*cols, "delta"], as_index=False)[["gain", "free_gain"]].sum()
    joined["fraction"] = np.nan
    frame = pd.concat([d, joined.assign(arm="BR")], ignore_index=True)
    result = pd.DataFrame(summarize(frame, cols + ["arm"]))
    for col in ("gain", "free_gain", "shift_gain", "flex_gain"):
        base = result[result.name == "outer"].set_index(["sample", "limit", "arm"])[col]
        result["loss_" + col] = (
            base.loc[pd.MultiIndex.from_frame(result[["sample", "limit", "arm"]])].to_numpy()
            - result[col].to_numpy()
        )
    return result


def study(p, arrays):
    models = dict(versions(p))
    for sample in ["best", "night"]:
        for lim in [None, 6]:
            for arm in "BR":
                parts = data(arrays, arm, sample, lim)
                for name, q in models.items():
                    sub = q[q.arm == arm]
                    for delta in GRID:
                        gain, free, fraction = scan(parts, sub, delta)
                        yield dict(
                            sample=sample,
                            limit=lim or 0,
                            arm=arm,
                            name=name,
                            delta=delta,
                            gain=gain,
                            free_gain=free,
                            fraction=fraction,
                        )


def run(out):
    p = locked_predictions()
    arrays = load()
    grid = pd.DataFrame(study(p, arrays))
    results = compare(grid)
    print(results.query("arm=='BR' and limit==6 and sample=='best'").round(2).to_string(index=False))
    write_csv(grid, out / "hi-north-shift-grid.csv")
    write_csv(results, out / "hi-north-shifts.csv")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out", type=Path, default=RESULTS)
    run(p.parse_args().out)
