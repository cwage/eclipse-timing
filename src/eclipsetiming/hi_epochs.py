"""Descriptive dates in the HI light curve and paired differences on the reserved B visits."""

import argparse
from itertools import product
from pathlib import Path

import numpy as np
import pandas as pd

from .core import RESULTS, table, write_csv
from .hi_clock import NPHASE, STEP
from .hi_first import DELAYS, bins, minute, series, summary

RANGES = [(2007, 2010), (2011, 2014), (2016, 2019), (2020, 2022), (2024, 2026)]
EDGES = np.arange(-152, 153, 16.0)


def signs(diff):
    """Two-sided conditional sensitivity to negating whole-visit differences."""
    if not 1 <= len(diff) <= 14 or not np.isfinite(diff).all():
        raise ValueError("Small finite contrast vector required")
    weights = np.array(list(product((-1, 1), repeat=len(diff))))
    value = diff.sum()
    values = weights @ diff
    extreme = (abs(values) >= abs(value) - 1.0e-10).sum()
    return dict(
        gain=value,
        better=sum(diff > 0),
        min_omit=value - max(diff),
        max_omit=value - min(diff),
        assignments=len(values),
        extreme=extreme,
        fraction=extreme / len(values),
    )


def contrasts(d):
    for method, g in d[d.side == "b"].groupby("method"):
        for name in ["fixed_gain", "fitted"]:
            frame = g.assign(fitted=np.maximum(g.coefficient, 0) ** 2)
            mat = frame.pivot(index="visit", columns="model", values=name)
            for key, ref in [
                ("velocity", "constant"),
                ("photometry", "constant"),
                ("quadratic", "constant"),
                ("velocity", "quadratic"),
                ("velocity", "photometry"),
            ]:
                diff = (mat[key] - mat[ref]).to_numpy()
                yield dict(
                    method=method, criterion=name, model=key, other=ref, n=len(diff), **signs(diff)
                )


def select(coverage):
    d = coverage[(coverage.role != "development") & (coverage.measured > 0) & (coverage.aperture > 0)]
    y = d.visit.str.slice(1, 3).astype(int) + 2000
    for j, (a, b) in enumerate(RANGES):
        name = f"{a}-{b}"
        use = d[y.between(a, b)]
        yield name, use
        if j < 2:
            for side in "ab":
                yield f"{name}-{side}", use[use.side == side]
    yield "validation", d[d.role == "validation"]
    yield "later", d[d.role == "later"]


def summarize(cases):
    o = cases[0].o
    profiles = []
    grid = []
    unique = set()
    samples = 0
    for c in cases:
        ph = c.phases["reference"]
        profiles.append(c.evaluate(ph, DELAYS / minute(o)))
        grid.append(c.evaluate(ph, STEP))
        q = c.phases["wide"]
        core = np.abs(q - np.rint(q)) <= o.sigma_phase
        unique.update(np.rint(q[core]).astype(int))
        samples += core.sum()
    trace = np.sum(profiles, axis=0)
    stack = np.sum(grid, axis=0)
    full_score = stack[0] / np.sqrt(stack[1])
    j = full_score.argmax()
    peak = ((j / NPHASE + 0.5) % 1 - 0.5) * minute(o)
    omit = []
    for p in profiles:
        a, b = trace - p
        omit.append(DELAYS[np.argmax(a / np.sqrt(b))])
    return dict(
        frames=sum(len(c.data) for c in cases),
        samples=samples,
        cycles=len(unique),
        global_min=peak,
        global_score=full_score[j],
        min_omit=min(omit),
        max_omit=max(omit),
    ), trace


def epochs(cov):
    rows = []
    pts = []
    for method in ("flux", "aperture"):
        curves = {}
        for name, use in select(cov):
            for v in use.visit:
                if v not in curves:
                    curves[v] = series(v, key=method)
            cases = [curves[v] for v in use.visit]
            if len(cases) < 2:
                raise ValueError("Need two or more visits per group")
            values, trace = summarize(cases)
            row = summary(cases[0].o, name, method, DELAYS, trace)
            rows.append(
                dict(
                    **row,
                    **values,
                    visits=len(use),
                    members=" ".join(use.visit),
                    btjd=use.median_btjd.mean(),
                )
            )
            pts.append(bins(cases, EDGES).assign(visit=name, method=method))
    return pd.DataFrame(rows), pd.concat(pts, ignore_index=True)


def run(out):
    groups, pts = epochs(table("hi-coverage", RESULTS))
    diff = pd.DataFrame(contrasts(table("hi-transfer-visits", RESULTS)))
    print(
        groups[
            [
                "visit",
                "method",
                "visits",
                "cycles",
                "frames",
                "delay_min",
                "lo_min",
                "hi_min",
                "global_min",
                "min_omit",
                "max_omit",
                "depth_pct",
            ]
        ]
        .round(2)
        .to_string(index=False)
    )
    print(diff[diff.criterion == "fixed_gain"].round(3).to_string(index=False))
    write_csv(groups, out / "hi-epochs.csv")
    write_csv(pts, out / "hi-epoch-bins.csv")
    write_csv(diff, out / "hi-transfer-contrasts.csv")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out", type=Path, default=RESULTS)
    run(p.parse_args().out)
