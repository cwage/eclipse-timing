"""Check the sensitivity of the faint LAMOST track to wavelength sections and model choices."""

import argparse
from itertools import permutations
from pathlib import Path

import numpy as np
import pandas as pd

from .core import RESULTS, write_csv
from .hi_mrs_profile import pattern
from .hi_mrs_search import (
    MAIN,
    WIDTH,
    blocks,
    context,
    curve,
    get_spectra,
    search,
    subsets,
    templates,
    velocity_grid,
)
from .hi_rvs_controls import GRID
from .hi_rvs_search import PREDICTION

DRAWS = 20000
SEED = 8411368


def trials(group, obs, order=2):
    tpl = pattern(group.arm, MAIN, WIDTH)
    test = templates(group, obs, tpl, velocity_grid(obs, GRID))
    y = group.project(group.y, order)
    z = group.project(test, order)
    # Shift all nights together by a random distance in each wavelength section.
    # This preserves observed temporal differences but moves the reference lines.
    w = 1 / np.mean(y * y)
    zz = w * np.sum(z * z, axis=(1, 2))
    fft = np.fft.rfft(z) * np.fft.rfft(y).conj()
    xy = w * np.fft.irfft(fft.sum(axis=1), n=y.shape[-1], axis=-1).T
    perm = w * np.einsum("kij,mij->mk", z, y[np.array(list(permutations(range(len(y))))), :])
    return xy, zz, perm


def blocktests(groups, obs):
    rng = np.random.default_rng(SEED)
    records = []
    parts = []
    for g in groups:
        xy, zz, p = trials(g, obs)
        if not np.allclose(p[0], xy[0]):
            raise ValueError("Wrong shift normalization")
        parts.append((xy, zz, p))
    idx = np.flatnonzero(GRID == PREDICTION).item()
    for arm, use in subsets(groups):
        power = np.zeros(len(GRID))
        score = np.zeros((DRAWS, len(GRID)))
        relabel = np.zeros_like(score)
        common = np.zeros((6, len(GRID)))
        actual = np.zeros(len(GRID))
        for j in np.flatnonzero(use):
            xy, zz, p = parts[j]
            actual += xy[0]
            common += p
            score += xy[rng.integers(len(xy), size=DRAWS)]
            relabel += p[rng.integers(len(p), size=DRAWS)]
            power += zz
        peak = actual / np.sqrt(power)
        for label, a in [("wavelength", score), ("night_by_block", relabel), ("common_night", common)]:
            ctrl = a / np.sqrt(power)
            for flag, b, c in [
                ("fixed", peak[idx], ctrl[:, idx]),
                ("search", peak.max(), ctrl.max(axis=1)),
            ]:
                records.append(
                    dict(
                        arm=arm,
                        control=label,
                        test=flag,
                        score=b,
                        n=len(c),
                        exceed=(c >= b - 1.0e-8).sum(),
                        median=np.median(c),
                        upper=np.quantile(c, 0.975),
                        high=np.max(c),
                    )
                )
    return pd.DataFrame(records)


def summarise(st, groups, order=2, case="default"):
    idx = np.flatnonzero(GRID == PREDICTION).item()
    for arm, sel in subsets(groups):
        opts = np.r_[-1, np.flatnonzero(sel)] if case == "default" and order == 2 else [-1]
        for j in opts:
            use = sel.copy()
            if j >= 0:
                use[j] = False
            fr, sc = curve(st, use)
            yield dict(
                arm=arm,
                case=case,
                order=order,
                exclude=groups[j].low if j >= 0 else 0,
                peak_k=GRID[sc.argmax()],
                peak=sc.max(),
                score=sc[idx],
                strength_pct=fr[idx] * 100,
            )


def alternatives(obs, data):
    for align in ["default", "predicted", "catalogue", "lasp"]:
        frame = obs.copy()
        if align != "default":
            col = {"predicted": "helio_mean_kms", "catalogue": "rv_br1", "lasp": "rv_lasp1"}[align]
            for arm in "BR":
                frame[arm] = obs[col]
        groups = list(blocks(frame, data))
        for order in [2, -1, 0, 1, 3] if align == "default" else [2]:
            st = search(frame, groups, ks=GRID, order=order)
            yield from summarise(st, groups, order, align)


def run(out):
    obs = context()
    data = get_spectra()
    groups = list(blocks(obs, data))
    controls = blocktests(groups, obs)
    tests = pd.DataFrame(alternatives(obs, data))
    print(controls.round(2).to_string(index=False))
    print(tests.query("arm=='both' and exclude==0").round(3).to_string(index=False))
    print(
        tests.query("exclude>0")
        .groupby("arm")[["peak_k", "score", "strength_pct"]]
        .agg(["min", "max"])
        .round(2)
    )
    write_csv(controls, out / "hi-mrs-controls.csv")
    write_csv(tests, out / "hi-mrs-omissions.csv")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out", type=Path, default=RESULTS)
    run(p.parse_args().out)
