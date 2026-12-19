"""Directly measure LAMOST wavelength differences in separate stretches of the spectrum."""

import argparse
from itertools import combinations
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.interpolate import CubicSpline
from scipy.ndimage import gaussian_filter1d
from scipy.optimize import minimize_scalar

from .core import DERIVED, RESULTS, C, table, write_csv

BLOCKS = {"B": list(range(4950, 5350, 50)), "R": [6380, 6430, 6480, 6600, 6650, 6700]}


def get_spectra():
    with np.load(DERIVED / "hi-mrs-spectra.npz") as z:
        return {k: z[k].astype(float) for k in z.files}


def smooth_signal(a, scale=600):
    """Relative depth with a smooth local reference, both in native sampling."""
    w, f, iv, q = a
    good = (iv > 0) & (q == 0) & np.isfinite(f)
    if good.sum() < 0.8 * len(w) or not np.all(np.diff(w) > 0):
        raise ValueError("Unreliable MRS data")
    v = C * np.log(w)
    g = np.interp(v, v[good], f[good])
    smooth = gaussian_filter1d(g, scale / np.median(np.diff(v)))
    return v, 1 - g / smooth, good


def peak(grid, curve):
    i = np.argmax(curve)
    if i == 0 or i == len(grid) - 1:
        return grid[i], curve[i]
    cost = CubicSpline(grid, -curve)
    opt = minimize_scalar(cost, method="bounded", bounds=(grid[i - 1], grid[i + 1]))
    if not opt.success:
        raise ValueError("Peak refinement failed")
    return opt.x, -opt.fun


def compare(a, b, blocks, scale=600):
    """Shift b relative to a. Positive means redder on the second date."""
    x, u, ok = smooth_signal(a, scale)
    y, v, valid = smooth_signal(b, scale)
    sample = CubicSpline(y, v, extrapolate=False)
    grid = np.arange(-250.0, 251.0, 5.0)
    parts = []
    for low in blocks:
        keep = (a[0] >= low) & (a[0] < low + 50) & ok
        use = x[keep]
        z = sample(use[:, None] + grid)
        if not np.isfinite(z).all():
            raise ValueError("Missing spectrum at the ends")
        observed = u[keep]
        # Interpolated bad pixels in b are omitted over the entire velocity grid.
        if (~valid).any():
            skip = abs(use[:, None] - y[~valid]).min(axis=1) < 275
            observed = observed[~skip]
            z = z[~skip]
        if len(z) < 230:
            raise ValueError("Too few reliable pixels")
        observed = observed - np.mean(observed)
        z -= z.mean(axis=0)
        parts.append(
            np.array([observed @ z, np.full(len(grid), observed @ observed), np.sum(z**2, axis=0)])
        )

    def score(data):
        ab, aa, bb = data
        return peak(grid, ab / np.sqrt(aa * bb))

    return score(np.sum(parts, axis=0)), [score(d) for d in parts]


def pairs(data, obs):
    reports = []
    sections = []
    for a, b in combinations(obs.sort_values("lmjm").itertuples(), 2):
        for label, blocks in BLOCKS.items():
            main, parts = compare(data[f"{label}{a.lmjm}"], data[f"{label}{b.lmjm}"], blocks)
            common = dict(arm=label, first=a.lmjm, second=b.lmjm, night_a=a.obsid, night_b=b.obsid)
            arr = np.array(parts)[:, 0]
            reports.append(
                dict(
                    **common,
                    rv_diff_kms=main[0],
                    correlation=main[1],
                    median_kms=np.median(arr),
                    mad_kms=np.median(abs(arr - np.median(arr))),
                    predicted_kms=b.helio_mean_kms - a.helio_mean_kms,
                    br_kms=b.rv_br1 - a.rv_br1,
                    lasp_kms=b.rv_lasp1 - a.rv_lasp1,
                    arm_kms=getattr(b, "rv_" + label.lower() + "1")
                    - getattr(a, "rv_" + label.lower() + "1"),
                )
            )
            for low, (shift, corr) in zip(blocks, parts, strict=True):
                sections.append(dict(**common, start_angstrom=low, rv_diff_kms=shift, correlation=corr))
    return pd.DataFrame(reports), pd.DataFrame(sections)


def summary(reports):
    rows = []
    for (a, b), part in reports.groupby(["night_a", "night_b"]):
        frame = part
        if a == b:
            frame = part[
                (part["first"] == part["first"].min()) & (part["second"] == part["second"].max())
            ]
        row = dict(
            night_a=a,
            night_b=b,
            pairs=len(frame) // 2,
            predicted_kms=frame.predicted_kms.mean(),
            br_kms=frame.br_kms.mean(),
            lasp_kms=frame.lasp_kms.mean(),
        )
        for arm, g in frame.groupby("arm"):
            row[arm + "_kms"] = g.rv_diff_kms.mean()
            row[arm + "_median_kms"] = g.median_kms.mean()
            row[arm + "_corr"] = g.correlation.mean()
        rows.append(row)
    return pd.DataFrame(rows)


def run(out):
    obs = table("hi-mrs-exposures", RESULTS)
    frame, chunks = pairs(get_spectra(), obs)
    sums = summary(frame)
    for data, name in [(frame, "pairs"), (chunks, "blocks"), (sums, "shifts")]:
        write_csv(data, out / f"hi-mrs-{name}.csv")
    print(sums.round(2).to_string(index=False))


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out", type=Path, default=RESULTS)
    run(p.parse_args().out)
