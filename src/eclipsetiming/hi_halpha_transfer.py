"""Estimate two-night H-alpha models and compare errors on the omitted night."""

import argparse
from pathlib import Path

import numpy as np
import pandas as pd

from .core import RESULTS, write_csv
from .hi_halpha import K, adjusted, bank, basis, gaussian, inputs, nights, profiles, remove
from .hi_halpha_checks import terrestrial
from .hi_rvs_search import PREDICTION


def templates(obs):
    g = nights(obs)
    fixed = np.array([PREDICTION])
    yield "fixed", fixed, bank(obs, grid=fixed)
    grid = K[(K >= 80) & (K <= 260)]
    yield "searched", grid, bank(obs, grid=grid)
    shift = K[abs(K) <= 300]
    v = obs.rv_lasp1.to_numpy()
    for label, reference in [("heliocentric", np.zeros(len(v))), ("earth", terrestrial(obs))]:
        yield label, shift, g @ gaussian(shift[:, None] + reference - v)
    # A localized excess comoving with the rotating surface of the bright star.
    phase = np.arange(0, 360.0, 2.5)
    dv = 65.0 * np.sin(2 * np.pi * obs.phase.to_numpy() + np.deg2rad(phase[:, None]))
    yield "rotation", phase, g @ gaussian(dv)


def predict(y, model, test):
    """Least squares on the two retained profiles with non-negative amplitude."""
    fit = np.arange(3) != test
    pair = model[:, fit]
    x = pair[:, 1] - pair[:, 0]
    d = np.diff(y[fit], axis=0)[0]
    power = np.sum(x * x, axis=1)
    amp = np.maximum(0, (x @ d) / np.maximum(power, 1.0e-10))
    best = np.argmin(np.sum((d - amp[:, None] * x) ** 2, axis=1))
    old = y[fit].mean(axis=0)
    forecast = old + amp[best] * (model[best, test] - pair[best].mean(axis=0))
    return best, amp[best], old, forecast


def cases(obs, data, refs):
    banks = list(templates(obs))
    for key, arr in [("native", data), ("field", adjusted(obs, data, refs))]:
        avg = nights(obs) @ profiles(obs, arr)[0]
        for degree in (0, 1, 2):
            q = basis(order=degree)
            y = remove(avg, q)
            for label, grid, model in banks:
                m = remove(model, q)
                for j, obsid in enumerate(obs.obsid.unique()):
                    i, a, base, pred = predict(y, m, j)
                    rms0 = 100 * np.sqrt(np.mean((y[j] - base) ** 2))
                    rms1 = 100 * np.sqrt(np.mean((y[j] - pred) ** 2))
                    yield dict(
                        data=key,
                        degree=degree,
                        model=label,
                        omitted=j + 1,
                        obsid=obsid,
                        parameter=grid[i],
                        pct=100 * a,
                        rms0_pct=rms0,
                        rms1_pct=rms1,
                        improved=rms1 < rms0,
                        variance_gain=1 - (rms1 / rms0) ** 2,
                    )


def run(out):
    df = pd.DataFrame(cases(*inputs()))
    print(df.query("model in ['fixed','searched'] and degree==0").round(4).to_string(index=False))
    print(
        df.groupby(["data", "degree", "model"])
        .agg(wins=("improved", "sum"), err=("rms1_pct", "mean"))
        .round(3)
        .unstack()
        .to_string()
    )
    write_csv(df, out / "hi-halpha-transfer.csv")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out", type=Path, default=RESULTS)
    run(p.parse_args().out)
