"""Measure the effect of reassigning and removing Gaia spectra for a fixed track."""

import argparse
from pathlib import Path

import numpy as np
import pandas as pd

from .core import RESULTS, C, targets, write_csv
from .hi_fetch import TIC
from .hi_mrs_search import KS, RANGE, Block, velocity_grid
from .hi_rvs_search import CA, PREDICTION, Spectra, geometry, signals, spectra

SEED = 8892026
DRAWS = 50000
GRID = KS[(KS >= RANGE[0]) & (KS <= RANGE[1])]


def nights(t):
    # Consecutive transits within one day of the previous transit stay together.
    if np.any(np.diff(t) < 0):
        raise ValueError("Sort times first")
    return np.cumsum(np.r_[0, np.diff(t) > 1.0])


def terms(block, template, order):
    data = block.project(block.y, order)
    models = block.project(template, order)
    rms = np.sqrt(np.mean(data**2))
    norm = np.sqrt(np.sum(models**2, axis=(1, 2)))
    pairs = (models @ data.T) / (norm[:, None, None] * rms)
    actual = np.trace(pairs, axis1=1, axis2=2)
    return pairs, actual, actual * rms / norm * 100


def metrics(ctrl, truth, kind):
    loc = np.argwhere(GRID == PREDICTION).item()
    for key, t, y in [("fixed", truth[loc], ctrl[:, loc]), ("search", truth.max(), ctrl.max(axis=1))]:
        yield dict(
            control=kind,
            test=key,
            n=len(y),
            score=t,
            exceed=int((y >= t).sum()),
            low=np.quantile(y, 0.025),
            median=np.median(y),
            high=np.quantile(y, 0.975),
            upper_999=np.quantile(y, 0.999),
            sd=y.std(),
        )


def simulate(pairs, actual, nid, perms, signs):
    loc = np.arange(len(nid))
    # One permutation across wavelengths and K. Row i of the template
    # bank now sees the residual of a different entire RVS spectrum.
    totals = np.zeros((len(perms), len(actual)))
    for start in range(0, len(perms), 500):
        stop = min(start + 500, len(perms))
        totals[start:stop] = pairs[:, loc, perms[start:stop]].sum(axis=-1).T
    yield from metrics(totals, actual, "permuted")
    contributions = pairs[:, loc, loc]
    ctrl = signs[:, nid] @ contributions.T
    yield from metrics(ctrl, actual, "night_signs")


def tests(block, obs, align, subset, order, shuffles):
    dv = velocity_grid(obs, GRID) - align
    test = signals(block.grid, dv)
    nid = nights(obs.btjd)
    pairs, actual, frac = terms(block, test, order)
    k = np.argwhere(GRID == PREDICTION).item()
    for item in simulate(pairs, actual, nid, *shuffles):
        yield dict(
            subset=subset,
            order=order,
            nights=len(set(nid)),
            fixed_pct=frac[k],
            peak_k=GRID[actual.argmax()],
            **item,
        )


def influence(block, obs, align, subset):
    nid = nights(obs.btjd)
    dv = velocity_grid(obs, GRID) - align
    test = signals(block.grid, dv)
    k = np.argwhere(GRID == PREDICTION).item()
    pairs, _, _ = terms(block, test, 2)
    for n in np.unique(nid):
        keep = nid != n
        part = Block("G", 8465, block.grid, block.y[keep])
        _, s, f = terms(part, test[:, keep, :], 2)
        loc = np.flatnonzero(~keep)
        yield dict(
            subset=subset,
            omitted=n,
            btjd=obs.btjd.iloc[loc[0]],
            count=len(loc),
            contribution=pairs[k, loc, loc].sum(),
            fixed_pct=f[k],
            fixed_score=s[k],
            peak_k=GRID[s.argmax()],
            peak=s.max(),
        )


def shuffles(obs, draws=DRAWS, seed=SEED):
    rng = np.random.default_rng(seed)
    ngroups = nights(obs.btjd).max() + 1
    return (
        rng.random((draws, len(obs))).argsort(axis=1),
        rng.choice([-1.0, 1.0], size=(draws, ngroups)),
    )


def run(out):
    sp = Spectra.load(TIC)
    obs = geometry(targets().loc[TIC], sp)
    align = obs.measured.to_numpy()
    base = spectra(sp, align)
    dist = np.abs(base.grid[:, None] - C * np.log(CA * 10)).min(axis=1)
    draws = shuffles(obs)
    rows = []
    drops = []
    for name, mask in [("full", dist >= 0), ("triplet", dist < 450), ("other", dist >= 450)]:
        group = Block("G", 8465, base.grid[mask], base.y[:, mask])
        for order in [2, -1, 0, 1, 3] if name == "full" else [2]:
            rows.extend(tests(group, obs, align, name, order, draws))
        drops.extend(influence(group, obs, align, name))
    frame = pd.DataFrame(rows)
    omitted = pd.DataFrame(drops)
    print(frame.query("order==2").round(3).to_string(index=False))
    print(omitted.groupby("subset")[["fixed_score", "fixed_pct", "peak_k"]].agg(["min", "max"]).round(3))
    write_csv(frame, out / "hi-rvs-controls.csv")
    write_csv(omitted, out / "hi-rvs-omissions.csv")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out", type=Path, default=RESULTS)
    run(p.parse_args().out)
