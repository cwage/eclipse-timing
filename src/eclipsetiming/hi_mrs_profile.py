"""Fit velocity and apparent rotational broadening with high resolution stellar models."""

import argparse
from functools import lru_cache
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.ndimage import gaussian_filter1d
from scipy.optimize import least_squares
from scipy.signal import fftconvolve

from .core import DERIVED, RESULTS, C, table, write_csv
from .hi_mrs_models import STEP
from .hi_mrs_relative import BLOCKS, get_spectra, smooth_signal

REF = "t5700z0"
R = 7500
SMOOTH = 600


def kernel(vsini, epsilon=0.6, step=STEP):
    """Average a limb-darkened disk over finite velocity bins."""
    if vsini < 1.0e-6:
        return np.ones(1)
    n = int(np.ceil(vsini / step))
    x = (np.arange(-n, n + 1)[:, None] + (np.arange(32) + 0.5) / 32 - 0.5) * step / vsini
    a = np.maximum(0, 1 - x**2)
    k = (2 * (1 - epsilon) * np.sqrt(a) + 0.5 * np.pi * epsilon * a).sum(axis=1)
    return k / k.sum()


@lru_cache(maxsize=64)
def base(arm, key, resolution=R):
    group = "rvs" if arm in "GH" else "mrs"
    with np.load(DERIVED / f"hi-{group}-templates.npz") as z:
        x = z[f"{arm}_v"]
        y = z[f"{arm}_{key}"].astype(float)
    # Source vectors were pre-smoothed with sigma = one velocity step.
    sigma = np.sqrt((C / resolution / np.sqrt(8 * np.log(2))) ** 2 - STEP**2)
    g = gaussian_filter1d(y, sigma / STEP)
    continuum = fftconvolve(g, np.exp(-0.5 * (np.arange(-1500, 1501) * STEP / SMOOTH) ** 2), mode="same")
    continuum /= np.sqrt(2 * np.pi) * SMOOTH / STEP
    return x, g, continuum


def pattern(arm, key=REF, vsini=0.0, resolution=R):
    x, g, cont = base(arm, key, resolution)
    k = kernel(vsini)
    return x, 1 - fftconvolve(g, k, mode="same") / fftconvolve(cont, k, mode="same")


def used(arr, label):
    ok = np.zeros(arr.shape[1], bool)
    for w in BLOCKS[label]:
        ok |= (arr[0] >= w) & (arr[0] < w + 50)
    return ok


def fit(arr, arm, key, resolution=R):
    x, y, ok = smooth_signal(arr, SMOOTH)
    select = used(arr, arm) & ok
    t = x[select]
    data = y[select]
    # Independent data-only choice of approximate shift.
    xp, yp = pattern(arm, key, 60.0, resolution)
    grid = np.arange(-250.0, 251.0, 10.0)
    c = np.array([np.corrcoef(data, np.interp(t - v, xp, yp))[0, 1] for v in grid])
    v0 = grid[c.argmax()]

    def errors(p):
        vel, width, scale = p
        xv, yv = pattern(arm, key, width, resolution)
        return data - scale * np.interp(t - vel, xv, yv)

    opt = least_squares(
        errors, [v0, 60, 1], bounds=([-275, 5, 0.15], [275, 160, 2.5]), x_scale="jac", diff_step=0.0002
    )
    if not opt.success:
        raise ValueError("MRS template fit failed")
    vel, width, scale = opt.x
    r = errors(opt.x)
    return dict(
        rv=vel,
        vsini=width,
        strength=scale,
        rms_pct=np.sqrt(np.mean(r**2)) * 100,
        corr=np.corrcoef(data, data - r)[0, 1],
        pixels=len(data),
    )


def profile(obs, data):
    for row in obs.itertuples():
        for arm in BLOCKS:
            for res in (R, 6500, 8500):
                for key in [REF, "t5700z5", "t5200z0", "t6000z0", "t6500z0"] if res == R else [REF]:
                    yield dict(
                        obsid=row.obsid,
                        lmjm=row.lmjm,
                        arm=arm,
                        template=key,
                        resolution=res,
                        predicted_kms=row.helio_mean_kms,
                        **fit(data[f"{arm}{row.lmjm}"], arm, key, res),
                    )


def run(out):
    obs = table("hi-mrs-exposures", RESULTS)
    frame = pd.DataFrame(profile(obs, get_spectra()))
    main = frame.loc[(frame.template == REF) & (frame.resolution == R)]
    print(main.round(3).to_string(index=False))
    print(
        frame.groupby(["arm", "template", "resolution"])[["vsini", "strength", "rms_pct", "corr"]]
        .mean()
        .round(3)
    )
    write_csv(frame, out / "hi-mrs-profiles.csv")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out", type=Path, default=RESULTS)
    run(p.parse_args().out)
