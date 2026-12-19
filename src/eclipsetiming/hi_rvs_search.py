"""Test the specific LAMOST secondary track with Gaia RVS observations."""

import argparse
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.interpolate import CubicSpline
from scipy.ndimage import gaussian_filter1d

from .core import RESULTS, C, targets, write_csv
from .hi_fetch import TIC
from .hi_history import models, parameters
from .hi_mrs_profile import SMOOTH, pattern
from .hi_mrs_search import KS, MAIN, WIDTH, Block, estimate, velocity_grid
from .orbit import orbit
from .spectra import CA, WAVE, Spectra

RVS = 11500
PREDICTION = 155


def geometry(o, sp):
    clocks = models(o)
    par, _ = parameters(o, clocks)
    c = clocks["pipeline"]
    coef = par[par.model == "pipeline"].iloc[0]
    _, v = orbit(o, sp.t)
    phase = c.advance(o, sp.t) % 1
    gamma = coef.gaia_gamma + c.k * v
    sine = np.sin(2 * np.pi * phase)
    return pd.DataFrame(
        dict(
            btjd=sp.t,
            transit=sp.transit,
            phase=phase,
            sine=sine,
            shared=gamma,
            measured=sp.v,
            expected=gamma - coef.gaia_amplitude * sine,
            secondary=gamma + PREDICTION * sine,
        )
    )


def spectra(sp, align):
    v = C * np.log(WAVE * 10)
    step = np.median(np.diff(v))
    x = v[(WAVE >= 846.5) & (WAVE <= 869.5)]
    rows = []
    for flux, rv in zip(sp.flux, align, strict=True):
        ok = np.isfinite(flux)
        f = np.interp(v, v[ok], flux[ok])
        continuum = gaussian_filter1d(f, SMOOTH / step)
        y = CubicSpline(v - rv, 1 - f / continuum, extrapolate=False)(x)
        if not np.all(np.isfinite(y)):
            raise ValueError("Insufficient spectral coverage")
        rows.append(y)
    return Block("G", 8465, x, np.array(rows))


def signals(grid, dv, key=MAIN, width=WIDTH):
    x, y = pattern("G", key, width, RVS)
    return np.interp(grid[None, None, :] - dv[:, :, None], x, y)


def score(block, obs, k, align, key=MAIN, width=WIDTH, order=2, offset=0):
    dv = velocity_grid(obs, k, offset) - align
    test = signals(block.grid, dv, key, width)
    st = estimate(block, test, order)
    xy, xx, rms = st.T
    return 100 * xy / xx, xy / np.sqrt(xx) / rms


def summary(label, group, obs, align, key=MAIN, width=WIDTH, order=2):
    f, s = score(group, obs, KS, align, key, width, order)
    i = KS == PREDICTION
    ix = np.flatnonzero((KS >= 80) & (KS <= 260))
    j = ix[np.argmax(s[ix])]
    top = np.argmax(s)
    return dict(
        case=label,
        n=len(obs),
        samples=len(group.grid),
        pred_score=s[i].item(),
        pred_pct=f[i].item(),
        opposite_k=KS[j],
        opposite_score=s[j],
        top_k=KS[top],
        top_score=s[top],
    )


def run(out, first=False):
    sp = Spectra.load(TIC)
    o = targets().loc[TIC]
    obs = geometry(o, sp)
    align = obs.measured.to_numpy()
    block = spectra(sp, align)
    f, s = score(block, obs, np.array([PREDICTION]), align)
    print("Full range at K =", PREDICTION, "strength %", f[0], "score", s[0], flush=True)
    if first:
        return
    rows = [summary("full", block, obs, align)]
    grids = []

    def add(name, seg, ob, rv, key=MAIN, width=WIDTH, order=2):
        rows.append(summary(name, seg, ob, rv, key, width, order))

    for label in ["measured", "expected"]:
        rv = obs[label].to_numpy()
        seg = spectra(sp, rv)
        frac, v = score(seg, obs, KS, rv)
        grids.append(pd.DataFrame(dict(align=label, k=KS, strength_pct=frac, score=v)))
        if label == "expected":
            add("expected", seg, obs, rv)
    for order in [-1, 0, 1, 3]:
        add(f"order_{order}", block, obs, align, order=order)
    for key in ["t3500z0", "t4200z0", "t4700z0", "t5700z0", "t3800z5"]:
        add(key, block, obs, align, key=key)
    for w in [0, 40, 60]:
        add(f"width_{w}", block, obs, align, width=w)
    dist = np.abs(block.grid[:, None] - C * np.log(CA * 10))
    for label, mask in [("triplet", dist.min(axis=1) < 450), ("other", dist.min(axis=1) >= 450)] + [
        (f"line{i + 1}", dist[:, i] < 450) for i in range(3)
    ]:
        add(label, Block("G", 8465, block.grid[mask], block.y[:, mask]), obs, align)
    for label, mask in [
        ("early", obs.btjd < 1050),
        ("late", obs.btjd >= 1050),
        ("far", abs(obs.sine) > 0.6),
        ("near", abs(obs.sine) <= 0.6),
        ("first25", obs.index < 25),
        ("last6", obs.index >= 25),
    ]:
        add(label, Block("G", 8465, block.grid, block.y[mask]), obs[mask], align[mask])
    df = pd.DataFrame(rows)
    print(df.round(2).to_string(index=False))
    write_csv(obs, out / "hi-rvs-forecast.csv")
    write_csv(pd.concat(grids, ignore_index=True), out / "hi-rvs-search.csv")
    write_csv(df, out / "hi-rvs-peaks.csv")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out", type=Path, default=RESULTS)
    p.add_argument("--first", action="store_true")
    args = p.parse_args()
    run(args.out, args.first)
