"""Conditional circular eclipse geometry and the orbit-averaged inclination scale."""

import argparse
from functools import lru_cache
from pathlib import Path

import numpy as np
import pandas as pd
from astropy import constants as const
from scipy.optimize import least_squares

from .core import DAY, PRIMARY, RESULTS, table, targets, write_csv
from .hi_chord_data import XS
from .hi_shape import blocked

PIVOT = 2022.0
# Third-light fractions are observational scenarios in the TESS band, not Gaia constraints.
LIGHT = {PRIMARY[0]: [0.0, 0.24, 0.40, 0.52, 0.65], PRIMARY[1]: [0.0, 0.17, 0.5, 0.7, 0.8]}
DEFAULT = {PRIMARY[0]: 0.24, PRIMARY[1]: 0.7}
LIMB = (0.55, 0.70)
STARTS = [(0.215, 0.36, 0.73), (0.163, 0.24, 0.59), (0.235, 0.61, 0.82)]
BOUNDS = np.array([(0.08, 0.41), (0.08, 1.25), (0.05, 0.96), (0.01, 0.8), (-0.15, 0.15), (-0.08, 0.08)])
# R1/a, radius ratio, impact/(1+k), mean surface brightness ratio, deg/yr, fractional change/yr.
FREE = {
    "constant": (0, 1, 2, 3),
    "angle": (0, 1, 2, 3, 4),
    "scale": (0, 1, 2, 3, 5),
    "both": (0, 1, 2, 3, 4, 5),
}
SCALES = np.array([0.05, 0.1, 0.1, 0.06, 0.025, 0.01])


@lru_cache(maxsize=1)
def physical():
    p = table("inner-scale", RESULTS)
    return p[(p.selection == "all") & (p.omitted == -1)].set_index("tic"), targets()


def secular(row, o, inc, node):
    """Instantaneous sky projection of the double-averaged quadrupole motion.

    node = unknown relative longitude of ascending nodes, radians. Other input
    angles and the result in degrees and degrees per Julian year respectively.
    """
    i, j = np.deg2rad([inc, o.inclination])
    mutual = np.cos(i) * np.cos(j) + np.sin(i) * np.sin(j) * np.cos(node)
    speed = 270 * 365.25 * row.mass_fraction * row.period / o.period**2 / (1 - o.eccentricity**2) ** 1.5
    return speed * mutual * np.sin(j) * np.sin(node)


def geometry(tic, p):
    systems, stars = physical()
    row, o = systems.loc[tic], stars.loc[tic]
    r, k, h, brightness, change, scale = p
    inc = np.rad2deg(np.arccos(h * r * (1 + k)))
    sin = np.sin(np.deg2rad(inc))
    a = row.inner_au * const.au.value / const.R_sun.value
    radius = a * r
    mass2 = row.secondary_mass / sin
    max_rate = np.max(abs(secular(row, o, inc, np.linspace(0, np.pi, 8193))))
    return dict(
        tic=tic,
        r1_a=r,
        k=k,
        impact=h * (1 + k),
        brightness=brightness,
        inc=inc,
        di_deg_yr=change,
        ds_yr=scale,
        rate_limit=max_rate,
        rate_ratio=abs(change) / max_rate,
        inner_a_sun=a,
        r1_sun=radius,
        r2_sun=radius * k,
        primary_mass=row.pair_mass - mass2,
        secondary_mass=mass2,
        synchronous=2 * np.pi * radius * const.R_sun.value / 1000 * sin / (DAY * row.period),
    )


def params(r):
    return np.array([r.r1_a, r.k, r.impact / (1 + r.k), r.brightness, r.di_deg_yr, r.ds_yr])


class Disk:
    """Subsample each actual phase bin and integrate over the detector exposure."""

    def __init__(self, d, precision=1):
        self.tic = int(d.tic.unique().item())
        self.d = d.reset_index(drop=True)
        self.time = d.year.to_numpy() - PIVOT
        self.y = d.loss.to_numpy()
        n = d.groupby(["phase", "sector"]).n.transform("sum").to_numpy()
        self.w = np.sqrt(24 * d.n.to_numpy() / n)
        self.primary = d.phase.to_numpy() == 0
        self.epochs = np.unique(d.sector)
        waves = []
        groups = []
        scales = []
        # Gauss-Legendre quadrature of the motion in a cadence.
        for dt in d["dt"].unique():
            i = np.nonzero(d["dt"].to_numpy() == dt)[0]
            count = precision * (9 if dt > 0.01 else 5 if dt > 0.004 else 2)
            nodes, weights = np.polynomial.legendre.leggauss(count)
            phase = d.iloc[i][XS].to_numpy()[:, :, None] + 0.5 * dt * nodes
            waves.append(np.sin(2 * np.pi * phase.ravel()) ** 2)
            groups.append(np.repeat(i, len(XS) * count))
            scales.append(np.tile(weights / (2 * len(XS)), len(i) * len(XS)))
        group = np.concatenate(groups)
        order = np.argsort(~self.primary[group], kind="stable")
        self.group = group[order]
        self.waves = np.concatenate(waves)[order]
        self.scales = np.concatenate(scales)[order]
        self.split = int(self.primary[group].sum())

    def model(self, p, dilution, limb=LIMB, offset=None):
        r, k, h, brightness, change, scale = p
        inc0 = np.arccos(r * h * (1 + k))
        delta = change * self.time if offset is None else np.broadcast_to(offset, self.time.shape)
        ci = np.cos(inc0 + np.deg2rad(delta))[self.group]
        z = np.sqrt(ci**2 + (1 - ci**2) * self.waves) / r
        area = k * k * brightness
        loss = np.r_[
            blocked(z[: self.split], k, limb[0]), area * blocked(z[self.split :] / k, 1 / k, limb[1])
        ]
        y = np.bincount(self.group, loss * self.scales, minlength=len(self.y))
        return 100 * (1.0 - dilution) * (1 + scale * self.time) * y / (1.0 + area)


def solve(grid, dilution, variant="angle", limb=LIMB, starts=None):
    if starts is None:
        j = 0.11 if grid.tic == PRIMARY[0] else 0.28
        starts = [np.array([r, k, h, j, 0.01, 0.0]) for r, k, h in STARTS]
    idx = np.array(FREE[variant])
    par = np.zeros(6)

    def err(q):
        par[idx] = q
        return (grid.model(par, dilution, limb) - grid.y) * grid.w

    trials = []
    for start in starts:
        fit = least_squares(
            err,
            start[idx],
            bounds=BOUNDS[idx].T,
            x_scale=SCALES[idx],
            max_nfev=160,
            ftol=1.0e-9,
            xtol=1.0e-9,
            diff_step=2.0e-5,
        )
        if fit.success:
            trials.append(fit)
    if not trials:
        raise ValueError(("Circular model failed", grid.tic, dilution, variant))
    result = min(trials, key=lambda f: f.cost)
    score = err(result.x)
    r = geometry(grid.tic, par)
    rms = 1e4 * np.sqrt(np.sum(score**2) / np.sum(grid.w**2))
    r.update(
        dilution=dilution,
        u1=limb[0],
        u2=limb[1],
        variant=variant,
        rms_ppm=rms,
        rms_deep=np.sqrt(
            np.average(
                (score[grid.primary] / grid.w[grid.primary]) ** 2, weights=grid.w[grid.primary] ** 2
            )
        ),
        rms_shallow=np.sqrt(
            np.average(
                (score[~grid.primary] / grid.w[~grid.primary]) ** 2, weights=grid.w[~grid.primary] ** 2
            )
        ),
        boundary=bool(result.active_mask.any()),
        ok=len(trials),
        attempts=len(starts),
        max_cost_ratio=max(f.cost for f in trials) / max(result.cost, 1.0e-20),
    )
    return r, par.copy()


def get(tic, source="medium", base="local", fast=False):
    d = table("hi-chord-bins", RESULTS)
    d = d[(d.tic == tic) & (d.source == source) & (d.baseline == base)]
    if fast:
        d = d[d["dt"] < 0.003]
    return d.reset_index(drop=True)


def run(out):
    records = []
    for tic in PRIMARY:
        grid = Disk(get(tic))
        for dilution in LIGHT[tic]:
            fit, p = solve(grid, dilution)
            records.append(fit)
            for mode in ["constant", "scale", "both"]:
                records.append(solve(grid, dilution, mode, starts=[p])[0])
            print(
                tic,
                dilution,
                "R1 R2 i di/dt limit",
                np.round([fit[k] for k in ["r1_sun", "r2_sun", "inc", "di_deg_yr", "rate_limit"]], 5),
                "rms",
                np.round([x["rms_ppm"] for x in records[-4:]], 3),
                flush=True,
            )
    write_csv(pd.DataFrame(records), out / "hi-chord-models.csv")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=RESULTS)
    run(parser.parse_args().out)
