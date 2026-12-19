"""The initial four crossings. Compare clocks and preserve a baseline for later checks."""

import argparse
from functools import lru_cache
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.optimize import minimize_scalar

from .core import DAY, DERIVED, RESULTS, table, targets, write_csv
from .hi_clock import DEPTH, SCIENCE, TIC, Curve, prepare

FIRST = ("A07", "A08", "A09", "A10")
DELAYS = np.arange(-180.0, 180.1, 0.5)


@lru_cache(maxsize=32)
def load(visit):
    positions = table(f"hi-{visit}-pos", DERIVED)
    fits = table(f"hi-{visit}-flux", RESULTS)
    fits["listed"] = fits.file.isin(table("hi-flags", DERIVED).file)
    return fits.merge(
        positions[["file", "utc", "btjd", "status"]], validate="many_to_one", on="file"
    ).sort_values("btjd")


def series(visit, star=SCIENCE, key="flux", variant="main"):
    df = load(visit)
    return prepare(df[df.star == star], key, variant)


def slope_phases(c, ds):
    return c.phases["reference"] / (1 + ds / (c.o.inner_days * DAY))


def short_period(curves):
    """One free parameter. Anchor to the TESS epoch and use the fixed 3.5% template."""

    def cost(d):
        a, b = sum(c.evaluate(slope_phases(c, d), [0])[:, 0] for c in curves)
        return DEPTH**2 * b - 2 * DEPTH * a

    grid = np.linspace(-1.5, 1.5, 61)
    j = int(np.argmin([cost(d) for d in grid]))
    bounds = (grid[max(0, j - 1)], grid[min(len(grid) - 1, j + 1)])
    fit = minimize_scalar(cost, bounds=bounds, method="bounded", options={"xatol": 1e-8})
    return fit.x


def minute(o):
    return o.inner_days * 1440


def summary(o, visit, mode, grid, trace):
    a, b = trace
    score = a / np.sqrt(b)
    best = int(score.argmax())
    profile = np.maximum(score, 0) ** 2
    # The connected interval against the local peak, in formal units.
    beyond = np.flatnonzero(profile < profile[best] - 1)
    lo = beyond[beyond < best]
    hi = beyond[beyond > best]
    return dict(
        visit=visit,
        method=mode,
        delay_min=grid[best],
        lo_min=grid[lo[-1]] if len(lo) else np.nan,
        hi_min=grid[hi[0]] if len(hi) else np.nan,
        score=score[best],
        depth_pct=100 * a[best] / b[best],
        depth_err_pct=100 / np.sqrt(b[best]),
        width_min=o.sigma_phase * minute(o),
    )


def predictions(c: Curve, ds: float):
    ref = c.phases["reference"]
    ph = dict(c.phases)
    ph["shorter"] = slope_phases(c, ds)
    return {key: np.median(ref - arr) * minute(c.o) for key, arr in ph.items()}


def bins(curves, edges):
    """Fit bin heights jointly with the time and detector terms. No assumed eclipse shape."""
    n = len(edges) - 1
    gram = np.zeros((n, n))
    rhs = np.zeros(n)
    count = np.zeros(n, dtype=int)
    cycles: list[tuple[float, int]] = []
    for c in curves:
        q = c.phases["reference"]
        d = (q - np.rint(q)) * minute(c.o)
        member = (d[:, None] >= edges[None, :-1]) & (d[:, None] < edges[None, 1:])
        basis = c.residual(member / c.sigma[:, None])
        gram += basis.T @ basis
        rhs += basis.T @ c.clean
        count += member.sum(axis=0)
        cycles.extend(
            zip(np.rint(q[member.any(1)]), np.argmax(member[member.any(1)], axis=1), strict=True)
        )
    inv = np.linalg.inv(gram)
    return pd.DataFrame(
        dict(
            minute=(edges[:-1] + edges[1:]) / 2,
            n=count,
            cycles=[len({k for k, i in cycles if i == j}) for j in range(n)],
            drop_pct=100 * inv @ rhs,
            err_pct=100 * np.sqrt(np.diag(inv)),
        )
    )


def run(folder):
    o = targets().loc[TIC]
    curves = [series(v) for v in FIRST]
    ds = short_period(curves)
    print("A07–A10 constant period correction", ds, "s")
    rows = []
    points = []
    for key in ("flux", "aperture"):
        samples = [series(v, key=key) for v in FIRST]
        tot = np.zeros((2, len(DELAYS)))
        for visit, c in zip(FIRST, samples, strict=True):
            trace = c.evaluate(c.phases["reference"], DELAYS / minute(o))
            tot += trace
            rows.append(
                {
                    **summary(o, visit, key, DELAYS, trace),
                    "frames": len(c.data),
                    **{k + "_min": v for k, v in predictions(c, ds).items()},
                    "correction_s": ds,
                }
            )
        rows.append(
            {
                **summary(o, "first_four", key, DELAYS, tot),
                "frames": sum(len(c.data) for c in samples),
                "correction_s": ds,
            }
        )
    for star in (SCIENCE, 3, 9):
        for group, visits in [
            ("development", ["A08"]),
            ("checks", ["A07", "A09", "A10"]),
            ("first_four", list(FIRST)),
        ]:
            samples = [series(v, star) for v in visits]
            points.append(bins(samples, np.arange(-180, 180.1, 15.0)).assign(star=star, sample=group))
    results = pd.DataFrame(rows)
    write_csv(results, folder / "hi-first.csv")
    write_csv(pd.concat(points), folder / "hi-first-bins.csv")
    print(
        results[
            [
                "visit",
                "method",
                "frames",
                "delay_min",
                "lo_min",
                "hi_min",
                "depth_pct",
                "wide_min",
                "shorter_min",
            ]
        ]
        .round(2)
        .to_string(index=False)
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out", type=Path, default=RESULTS)
    run(p.parse_args().out)
