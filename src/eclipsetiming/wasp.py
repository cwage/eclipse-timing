"""Exploratory night-by-night sensitivity checks for HD 108526."""

import argparse
from pathlib import Path

import numpy as np
import pandas as pd
from astropy.time import Time

from .core import DERIVED, RESULTS, table, targets, write_csv
from .ground import predict_phases
from .orbit import solve
from .timing import trapezoid

GRID = np.arange(-60.0, 60.1, 0.5)


def nightly(d, o, events, degree, profile="gaussian", width=1.0, alternative=None):
    t = d.btjd.to_numpy()
    y = d.dmag.to_numpy()
    linear, wide = predict_phases(o, t, events)
    if alternative is not None:
        wide = alternative
    phases = np.column_stack((linear - np.rint(linear), wide - np.rint(wide)))
    labels = np.floor(t).astype(int)
    a, b, meta = [], [], []
    curves = []
    for night in np.unique(labels):
        idx = (labels == night) & (abs(phases[:, 0]) < 0.10)
        if idx.sum() < 8 or min(abs(phases[idx, 0])) > 0.045:
            continue
        h = np.polynomial.polynomial.polyvander((t[idx] - np.mean(t[idx])) / 0.1, degree)
        residual = np.eye(sum(idx)) - h @ np.linalg.pinv(h)
        f = residual @ y[idx]
        q = phases[idx].T[:, None, :] - GRID[None, :, None] / o.inner_days / 1440
        if profile == "gaussian":
            shape = np.exp(-0.5 * (q / (o.sigma_phase * width)) ** 2)
        else:
            shape = trapezoid(q, 0.004, 0.037, 0.00024)
        p = shape @ residual
        a.append(p @ f)
        b.append((p * p).sum(axis=-1))
        meta.append(
            dict(
                night=night,
                n=int(idx.sum()),
                btjd=t[idx].mean(),
                year=int(Time(t[idx].mean() + 2457000, format="jd", scale="tdb").strftime("%Y")),
                shift_min=np.mean(phases[idx, 0] - phases[idx, 1]) * o.inner_days * 1440,
            )
        )
        curves.append((h, idx))
    aa, bb = np.stack(a, axis=-1), np.stack(b, axis=-1)
    amp = aa[1, len(GRID) // 2].sum() / bb[1, len(GRID) // 2].sum()
    corrected = []
    for h, idx in curves:
        model = amp * np.exp(-0.5 * (phases[idx, 1] / o.sigma_phase) ** 2)
        base = h @ solve(h, y[idx] - model)
        corrected.append(
            pd.DataFrame(
                dict(
                    btjd=t[idx],
                    night=labels[idx],
                    linear_min=phases[idx, 0] * o.inner_days * 1440,
                    wide_min=phases[idx, 1] * o.inner_days * 1440,
                    adjusted_mmag=(y[idx] - base) * 1000,
                )
            )
        )
    return pd.DataFrame(meta), aa, bb, pd.concat(corrected, ignore_index=True)


def optimum(a, b, w):
    with np.errstate(divide="ignore", invalid="ignore"):
        power = np.maximum(0, a @ w) ** 2 / (b @ w)
    power = np.nan_to_num(power)
    return GRID[np.argmax(power, axis=1)], power[:, len(GRID) // 2]


def check(meta, a, b):
    n = len(meta)
    shifts, scores = optimum(a, b, np.ones(n))
    w = np.random.default_rng(100).multinomial(n, np.ones(n) / n, size=3000)
    draws, _ = optimum(a, b, w.T)
    deleted, delete_scores = optimum(a, b, (1 - np.eye(n)))
    result = dict(
        nights=n,
        points=meta.n.sum(),
        sse_reduction=scores[1] - scores[0],
        deletions_favour_wide=int((delete_scores[1] > delete_scores[0]).sum()),
    )
    for i, key in enumerate(["linear", "wide"]):
        lo, hi = np.percentile(draws[i], [2.5, 97.5])
        result.update(
            {
                key + "_min": shifts[i],
                key + "_lo": lo,
                key + "_hi": hi,
                key + "_omit_min": min(deleted[i]),
                key + "_omit_max": max(deleted[i]),
            }
        )
    return result


def run(folder):
    o = targets().loc[135422623]
    d = table("archive-photometry", DERIVED)
    events = table("events", DERIVED)
    f = d[d.source == "WASP"]
    raw = d[d.source == "WASP_raw"]
    matched = raw[raw.hjd.isin(f.hjd)]
    results = []
    for name, sample in [("corrected", f), ("raw", raw), ("matched_raw", matched)]:
        for label, deg, shape, w in [
            ("constant", 0, "gaussian", 1.0),
            ("slope", 1, "gaussian", 1.0),
            ("narrow", 1, "gaussian", 0.85),
            ("wide", 1, "gaussian", 1.15),
            ("trapezoid", 1, "trapezoid", 1.0),
        ]:
            nights, a, b, points = nightly(sample, o, events, deg, shape, w)
            results.append(dict(series=name, setting=label, year="all", **check(nights, a, b)))
            if label == "slope":
                for year, take in nights.groupby("year"):
                    results.append(
                        dict(
                            series=name,
                            setting=label,
                            year=str(year),
                            **check(take, a[:, :, take.index], b[:, :, take.index]),
                        )
                    )
                if name == "corrected":
                    write_csv(nights, folder / "wasp-nights.csv")
                    write_csv(points, folder / "wasp-profiles.csv")
    df = pd.DataFrame(results)
    print(df[df.setting == "slope"].to_string(index=False))
    write_csv(df, folder / "wasp-sensitivity.csv")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out", type=Path, default=RESULTS)
    run(p.parse_args().out)
