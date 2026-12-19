"""Search for a travelling set of weak lines after cancellation of the common spectrum."""

import argparse
from dataclasses import dataclass
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.interpolate import CubicSpline

from .core import RESULTS, C, table, targets, write_csv
from .hi_fetch import TIC
from .hi_history import models, parameters
from .hi_mrs_profile import REF, R, pattern
from .hi_mrs_relative import BLOCKS, get_spectra, smooth_signal

KS = np.arange(-350, 351, 5)
MAIN = "t3800z0"
WIDTH = 20
DV = 8.0
RANGE = (80, 260)


@dataclass
class Block:
    arm: str
    low: int
    grid: np.ndarray
    y: np.ndarray

    def project(self, z, order=2):
        # Project the average profile and derivatives identically from all nights.
        avg = self.y.mean(axis=0)
        basis = [np.ones(len(avg)), np.linspace(-1, 1, len(avg))]
        if order >= 0:
            basis.append(avg)
            for _ in range(order):
                basis.append(np.gradient(basis[-1]))
        q, _ = np.linalg.qr(np.column_stack(basis))
        a = z - z.mean(axis=-2, keepdims=True)
        return a - a @ q @ q.T


def context():
    obs = table("hi-mrs-exposures", RESULTS).sort_values("lmjm")
    fits = table("hi-mrs-profiles", RESULTS)
    o = targets().loc[TIC]
    coef, _ = parameters(o, models(o))
    amp = coef.loc[coef.model == "pipeline", "gaia_amplitude"].item()
    obs = obs.copy()
    obs["sine"] = np.sin(obs.phase * 2 * np.pi)
    obs["shared"] = obs.helio_mean_kms + amp * obs.sine
    for arm in BLOCKS:
        sub = fits[(fits.template == REF) & (fits.resolution == R) & (fits.arm == arm)].set_index("lmjm")
        obs[arm] = sub.loc[obs.lmjm, "rv"].to_numpy()
    return obs.reset_index(drop=True)


def nights(obs):
    counts = np.unique(obs.obsid, return_counts=True)[1]
    codes = np.unique(obs.obsid, return_inverse=True)[1]
    n = np.arange(len(counts))
    return (n[:, None] == codes) / counts[:, None]


def blocks(obs, data):
    combine = nights(obs)
    for arm, limits in BLOCKS.items():
        functions = []
        missing = []
        for row in obs.itertuples():
            x, y, ok = smooth_signal(data[f"{arm}{row.lmjm}"])
            x = x - getattr(row, arm)
            functions.append(CubicSpline(x, y, extrapolate=False))
            missing.extend(x[~ok])
        bad = np.asarray(missing)
        for low in limits:
            x = np.arange(C * np.log(low) + DV / 2, C * np.log(low + 50), DV)
            if len(bad):
                x = x[(abs(x[:, None] - bad).min(axis=1) > 18)]
            y = np.array([f(x) for f in functions])
            if not np.isfinite(y).all():
                raise ValueError("MRS shifts leave the spectral range")
            yield Block(arm, low, x, combine @ y)


def velocity_grid(obs, ks, offset=0):
    return obs.shared.to_numpy() + offset + ks[:, None] * obs.sine.to_numpy()


def templates(block, obs, spec, velocities):
    x, y = spec
    dv = velocities - obs[block.arm].to_numpy()
    z = np.interp(block.grid[None, None, :] - dv[:, :, None], x, y)
    return nights(obs) @ z


def estimate(block, trial, order=2):
    observed = block.project(block.y, order)
    test = block.project(trial, order)
    xy = np.sum(observed * test, axis=(1, 2))
    xx = np.sum(test**2, axis=(1, 2))
    rms = np.sqrt(np.mean(observed**2))
    return np.column_stack([xy, xx, np.full(len(xx), rms)])


def curve(st, use):
    # Equal weight per sample within each arm, or scale by residual variance.
    xy, xx, rms = np.moveaxis(st[use], 2, 0)
    weight = 1 / rms**2
    power = (xx * weight).sum(axis=0)
    total = (xy * weight).sum(axis=0)
    return total / power, total / np.sqrt(power)


def subsets(groups):
    return [("both", np.ones(len(groups), bool))] + [
        (arm, np.array([b.arm == arm for b in groups])) for arm in BLOCKS
    ]


def search(obs, groups, key=MAIN, width=WIDTH, ks=KS, offset=0, order=2):
    specs = {arm: pattern(arm, key, width) for arm in BLOCKS}
    v = velocity_grid(obs, ks, offset)
    return np.array([estimate(b, templates(b, obs, specs[b.arm], v), order) for b in groups])


def describe(obs, groups, stats, key, width, subset="all", ks=KS):
    records = []
    for arm, use in subsets(groups):
        frac, score = curve(stats, use)
        for name, (lo, hi) in [
            ("opposite", RANGE),
            ("same", (-350, -150)),
            ("slow", (-25, 25)),
            ("all", (-350, 350)),
        ]:
            ix = np.flatnonzero((ks >= lo) & (ks <= hi))
            j = ix[np.argmax(score[ix])]
            records.append(
                dict(
                    subset=subset,
                    template=key,
                    width=width,
                    arm=arm,
                    region=name,
                    k=ks[j],
                    peak=score[j],
                    strength_pct=frac[j] * 100,
                    edge=ks[j] in (lo, hi),
                    positive_blocks=np.sum(stats[use, j, 0] > 0),
                    blocks=use.sum(),
                )
            )
    return records


def run(out):
    obs = context()
    data = get_spectra()
    cases = {"all": obs}
    for i, n in enumerate(obs.obsid.unique()):
        cases["omit" + str(i + 1)] = obs[obs.obsid != n]
    records = []
    grid = []
    for sub, frame in cases.items():
        groups = list(blocks(frame, data))
        tests = [(MAIN, WIDTH)]
        if sub == "all":
            tests += [
                (key, WIDTH)
                for key in ["t3500z0", "t4200z0", "t4700z0", "t5200z0", REF, "t6500z0", "t3800z5"]
            ]
            tests += [(MAIN, w) for w in (0, 40, 60)]
        for key, width in tests:
            st = search(frame, groups, key, width)
            records.extend(describe(frame, groups, st, key, width, sub))
            for arm, use in subsets(groups):
                frac, score = curve(st, use)
                grid.append(
                    pd.DataFrame(
                        dict(
                            subset=sub,
                            template=key,
                            width=width,
                            arm=arm,
                            k=KS,
                            strength_pct=100 * frac,
                            score=score,
                        )
                    )
                )
    peaks = pd.DataFrame(records)
    print(
        peaks.query("template==@MAIN and width==@WIDTH and (region=='opposite' or subset=='all')")
        .round(2)
        .to_string(index=False)
    )
    print(
        peaks.query("arm=='both' and subset=='all' and region=='opposite'")
        .round(2)
        .to_string(index=False)
    )
    write_csv(peaks, out / "hi-mrs-peaks.csv")
    write_csv(pd.concat(grid, ignore_index=True), out / "hi-mrs-search.csv")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out", type=Path, default=RESULTS)
    run(p.parse_args().out)
