"""Stress tests of calcium line widths and the relative motion suggested by the clock."""

import argparse
from itertools import combinations
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.optimize import minimize_scalar
from scipy.stats import kendalltau

from .core import PRIMARY, RESULTS, table, write_csv
from .line_power import WINDOWS, compare, gaussian, indicators, physics
from .spectra import Spectra

LINES = {
    "all": (0, 1, 2),
    "850": (0,),
    "854": (1,),
    "866": (2,),
    "850+854": (0, 1),
    "850+866": (0, 2),
    "854+866": (1, 2),
}


def pairing(u, v, r):
    """Select disjoint matches without using fluxes or widths. First is expected to be wider."""
    wide = abs(u + r * v)
    reverse = abs(u - r * v)
    candidates = []
    for i, j in combinations(range(len(u)), 2):
        if (
            min(abs(u[i]), abs(u[j])) < 0.45
            or abs(u[i] - u[j]) > 0.085
            or abs(v[i] - v[j]) < 0.5 * np.ptp(v)
        ):
            continue
        delta = wide[i] - wide[j]
        if delta * (reverse[i] - reverse[j]) >= 0:
            continue
        candidates.append((abs(delta), i if delta > 0 else j, j if delta > 0 else i))
    taken: set[int] = set()
    for _, a, b in sorted(candidates, reverse=True):
        if a not in taken and b not in taken:
            yield a, b
            taken.update((a, b))


def matched(d, r):
    rows = []
    for ix, (i, j) in enumerate(pairing(d.u.to_numpy(), d.v.to_numpy(), r)):
        a, b = d.iloc[i], d.iloc[j]
        rows.append(
            dict(
                tic=int(a.tic),
                order=ix,
                wide_id=d.transit_id.iloc[i],
                narrow_id=d.transit_id.iloc[j],
                wide_btjd=a.btjd,
                narrow_btjd=b.btjd,
                wide_u=a.u,
                narrow_u=b.u,
                wide_v=a.v,
                narrow_v=b.v,
                wide_pred=abs(a.predicted_separation),
                narrow_pred=abs(b.predicted_separation),
                wide_sigma=a.width,
                narrow_sigma=b.width,
                measured_difference=a.width - b.width,
                power1=a.p1_all - b.p1_all,
                power2=a.p2_all - b.p2_all,
                strong=a.p1_strong - b.p1_strong,
            )
        )
    return rows


def best_ratio(y, u, v):
    """Global grid plus a local refinement of the best nonnegative-slope fit."""
    residual = y - y.mean()
    terms = np.array([u * u, 2 * u * v, v * v])
    terms = terms - terms.mean(axis=1, keepdims=True)
    a = terms @ residual
    m = terms @ terms.T

    def merit(w):
        z = np.stack([np.ones_like(w), w, w * w])
        return -np.square(np.maximum(a @ z, 0.0)) / np.sum(z * (m @ z), axis=0)

    grid = np.linspace(-0.5, 0.5, 1001)
    i = np.argmin(merit(grid))
    if i == 0 or i == len(grid) - 1:
        return grid[i]
    return minimize_scalar(
        merit, method="bounded", bounds=(grid[i - 1], grid[i + 1]), options={"xatol": 1.0e-11}
    ).x


def relation(y, x, constant=False):
    dx = x - x.mean()
    slope = 0.0 if constant else max(0.0, (y - y.mean()) @ dx / (dx @ dx))
    return y.mean() - slope * x.mean(), slope


def crossval(d, y, example):
    u, v, g = d.u.to_numpy(), d.v.to_numpy(), d.group.to_numpy()
    rows = []
    errors = []
    for name, r in [
        ("flat", 0.0),
        ("short", 0.0),
        ("illustration", example),
        ("opposite", -example),
        ("free", None),
    ]:
        prediction = np.empty_like(y)
        ratios = []
        for group in np.unique(g):
            train = g != group
            estimate = best_ratio(y[train], u[train], v[train]) if r is None else r
            ratios.append(estimate)
            x = (u + estimate * v) ** 2
            intercept, slope = relation(y[train], x[train], name == "flat")
            prediction[~train] = intercept + slope * x[~train]
        ratio = best_ratio(y, u, v) if r is None else r
        x = (u + ratio * v) ** 2
        intercept, slope = relation(y, x, name == "flat")
        e = (prediction - y) ** 2
        errors.append(e)
        rows.append(
            dict(
                model=name,
                n=len(y),
                ratio=ratio,
                low=min(ratios),
                high=max(ratios),
                tau=kendalltau(x, y).statistic if name != "flat" else np.nan,
                intercept=intercept,
                slope=slope,
                cv_rmse=np.sqrt(e.mean()),
            )
        )
    for row, e in zip(rows, errors, strict=True):
        delta = errors[1] - e
        row.update(
            gain_pct=100 * delta.sum() / errors[1].sum(),
            improved=int(sum(np.bincount(g, weights=delta) > 0)),
            groups=len(np.unique(g)),
        )
    return rows


def review(tic, folder):
    all_visits = table("line-powers", folder)
    spectra = Spectra.load(tic)
    a, D = physics(tic, folder)
    r = D / a.K1
    records = []
    results = []
    forecasts: list[dict] = []
    pairs = []
    for window in WINDOWS:
        d = all_visits[(all_visits.tic == tic) & (all_visits.window == window)].reset_index(drop=True)
        if not np.array_equal(d.transit_id.astype("int64"), spectra.transit):
            raise ValueError("Unmatched spectra")
        if window == 300:
            pairs = matched(d, r)
        u, v, g = d.u.to_numpy(), d.v.to_numpy(), d.group.to_numpy()
        for moving in (False, True):
            for lines, indices in LINES.items():
                if lines == "all" and not moving:
                    center, width = d.center.to_numpy(), d.width.to_numpy()
                else:
                    center, width = gaussian(
                        spectra.flux, window, indices, spectra.v if moving else None
                    )
                row = dict(tic=tic, window=window, moving=moving, lines=lines)
                bound = (width < 15.01) | (width > 169.99) | (abs(center) > 144.99)
                records.append(
                    pd.DataFrame(
                        dict(**row, transit_id=spectra.transit, center=center, width=width, limit=bound)
                    )
                )
                cases = [("width2", width * width, np.ones(len(width), bool))]
                if lines == "all":
                    cases.extend(
                        [
                            ("width", width, np.ones(len(width), bool)),
                            ("log", np.log(width), np.ones(len(width), bool)),
                            ("trimmed", width * width, width < width.max()),
                            ("outside", width * width, d.outside.to_numpy()),
                        ]
                    )
                for variant, y, take in cases:
                    obj = dict(**row, variant=variant, limits=int(bound[take].sum()))
                    comp = compare(y[take], indicators(u[take], v[take]), g[take])
                    results.append(dict(**obj, **comp))
                    if lines == "all":
                        forecasts.extend(dict(**obj, **m) for m in crossval(d[take], y[take], r))
    return pd.concat(records), pd.DataFrame(results), pd.DataFrame(forecasts), pd.DataFrame(pairs)


def analyze(folder):
    values = [review(tic, folder) for tic in PRIMARY]
    products = ["line-width-visits", "line-width-check", "line-width-scale", "line-width-pairs"]
    for k, name in enumerate(products):
        frame = pd.concat([v[k] for v in values])
        write_csv(frame, folder / f"{name}.csv")
        if k == 1:
            print(
                frame.query("window==300 and variant=='width2' and moving==False")[
                    ["tic", "lines", "limits", "ratio", "cross", "gain_pct", "improved"]
                ]
                .round(3)
                .to_string(index=False)
            )
        if k == 2:
            print(
                frame.query("window==300 and moving==False and variant=='width2'")
                .round(3)
                .to_string(index=False)
            )
        if k == 3:
            print(
                frame[
                    [
                        "tic",
                        "order",
                        "wide_pred",
                        "narrow_pred",
                        "measured_difference",
                        "power1",
                        "power2",
                    ]
                ]
                .round(2)
                .to_string(index=False)
            )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=RESULTS)
    analyze(parser.parse_args().out)
