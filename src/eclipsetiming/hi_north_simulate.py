"""Ability of the MRS data to distinguish the saved, nearly coincident profile predictions."""

import argparse
from pathlib import Path

import numpy as np
import pandas as pd

from .core import RESULTS, write_csv
from .hi_north_data import load, locked_predictions
from .hi_north_test import data, expected, original

DRAWS = 20_000


def agreement(unit, score):
    correlation = unit[0] @ unit[1]
    if abs(correlation) > 1 + 1.0e-12:
        raise ValueError("Unnormalized prediction")
    return correlation, np.maximum(score, 0.0) ** 2 * (1 - correlation**2)


def projections(pieces, models):
    rows = [expected(pieces, m[m.arm == pieces[0].arm]) for m in models]
    y = rows[0][0]
    vectors = np.array([x / np.linalg.norm(x) for _, x, _ in rows])
    scores = vectors @ y
    corr, sensitivity = agreement(vectors, scores)
    wave = np.concatenate([p.wave for p in pieces])
    return wave, y, vectors, scores, corr, sensitivity


def simulation(wave, y, unit, scores, chunk, rng, draws=DRAWS):
    # The score with a free nonnegative depth is max(0, <y,x/|x|>)^2.
    # Both candidate templates have already been projected off each continuum.
    # Therefore only two scalar products per noise realization are needed.
    pred = np.maximum(scores, 0)[:, None] * unit
    mean = pred @ unit.T
    if chunk == 0:
        cov = unit @ unit.T
        noise = rng.multivariate_normal(np.zeros(2), cov, size=draws)
        new = mean[:, None, :] + noise
    else:
        _, codes = np.unique(np.floor(wave / chunk), return_inverse=True)
        signs = rng.integers(0, 2, size=(draws, codes.max() + 1), dtype=np.int8) * 2 - 1
        new = []
        for h in range(2):
            blocks = np.column_stack([np.bincount(codes, weights=(y - pred[h]) * z) for z in unit])
            new.append(mean[h] + signs @ blocks)
        new = np.stack(new)
    z = np.maximum(new, 0.0) ** 2
    return z[:, :, 1] - z[:, :, 0]


def cases(pred, arrays):
    p = original(pred)
    models = [p[p.model == name] for name in ("one", "outer")]
    alt = pred[(pred["mask"] == "unflagged") & (pred.model == "outer")]
    rng = np.random.default_rng(84743755)
    for sample in ("best", "night"):
        for limit in (6, None):
            for test, groups in [("one_outer", models), ("omitted_outer", [alt, models[1]])]:
                sums = {chunk: np.zeros((2, DRAWS)) for chunk in [0, 5, 20, 50]}
                gains = {}
                diags = {}
                for arm in "BR":
                    pieces = data(arrays, arm, sample, limit)
                    wave, values, unit, scores, corr, expect = projections(pieces, groups)
                    gains[arm] = np.diff(np.maximum(scores, 0) ** 2).item()
                    diags.update(
                        {
                            arm + "_corr": corr,
                            arm + "_expected0": -expect[0],
                            arm + "_expected1": expect[1],
                        }
                    )
                    for chunk, arr in sums.items():
                        arr += simulation(wave, values, unit, scores, chunk, rng)
                delta = sum(gains.values())
                for chunk, arr in sums.items():
                    for i in (0, 1):
                        a, b, c = np.quantile(arr[i], [0.025, 0.5, 0.975])
                        yield dict(
                            sample=sample,
                            limit=limit,
                            test=test,
                            chunk=chunk,
                            truth=i,
                            draws=DRAWS,
                            actual=delta,
                            blue=gains["B"],
                            red=gains["R"],
                            accuracy=np.mean(arr[i] * (2 * i - 1) > 0),
                            at_or_below=np.mean(arr[i] <= delta),
                            low=a,
                            median=b,
                            high=c,
                            **diags,
                        )


def run(out):
    result = pd.DataFrame(cases(locked_predictions(), load()))
    write_csv(result, out / "hi-north-simulation.csv")
    print(
        result.query("sample=='best' and chunk in [0,20] and limit==6").round(4).to_string(index=False)
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out", type=Path, default=RESULTS)
    run(p.parse_args().out)
