"""Timing comparison for HI-1 photometry, with no phase fitted in the primary tests."""

from dataclasses import dataclass

import numpy as np
import pandas as pd
from scipy.interpolate import BSpline
from scipy.special import ndtr

from .core import DAY, DERIVED, RESULTS, ROOT, table, targets
from .ground import predict_phases
from .hi_fetch import TIC
from .hi_patches import STARS
from .hi_phot import mad, med

WORK = ROOT / "data/work/stereo"
CLOCKS = ("reference", "linear", "wide", "bridge", "minus_cycle", "plus_cycle")
NPHASE = 360
STEP = np.arange(NPHASE) / NPHASE
DEPTH = 0.035
SCIENCE = STARS[0]


def phases(o, t):
    """Positive delays move a dip to a higher phase in the reference clock."""
    ref = (t - o.epoch_btjd) / o.inner_days
    linear, wide = predict_phases(o, t, table("events", DERIVED))
    f = table("fleming-transfer", RESULTS)
    epoch = table("fleming-epochs", RESULTS).btjd.median()
    offset = f.loc[(f.model == "sine") & (f.clock == "reference"), "old_free_offset_cycles"].item()
    q = (t - o.epoch_btjd) / (epoch - o.epoch_btjd)
    return dict(
        zip(CLOCKS, [ref, linear, wide, *(ref - (offset + k) * q for k in (0, -1, 1))], strict=True)
    )


def dip(phase, o):
    """Mean of the TESS-width Gaussian during a nominal 30 minute sequence."""
    half = 900 / (DAY * o.inner_days)
    z = phase - np.rint(phase)
    return (
        np.sqrt(2 * np.pi)
        * o.sigma_phase
        / (2 * half)
        * (ndtr((z + half) / o.sigma_phase) - ndtr((z - half) / o.sigma_phase))
    )


def controls(t, x, y, o, variant="main"):
    """Allow for slow variations and subpixel position, without fitting any sharp dip."""
    z = t - t.min()
    spacing = 0.50 if variant != "stiff" else 1.0
    knots = np.r_[np.zeros(4), np.arange(spacing, z.max() - 0.08, spacing), np.repeat(z.max(), 4)]
    spline = BSpline.design_matrix(z, knots, 3).toarray()
    orbit = z / o.inner_days
    signals = [orbit, 2 * orbit]
    if variant != "simple":
        signals += [x, y, 2 * x, 2 * y, x + y, x - y]
    return np.column_stack([spline, *(f(2 * np.pi * a) for a in signals for f in (np.sin, np.cos))])


def smoothing(z, n):
    return pd.Series(z).rolling(n, center=True, min_periods=8).median().to_numpy()


def estimate_noise(flux):
    loc = smoothing(flux, 25)
    residual = flux - loc
    scale = 1.4826 * smoothing(abs(residual), 71)
    return loc, np.clip(scale, 0.005, 0.5)


@dataclass
class Curve:
    o: pd.Series
    data: pd.DataFrame
    phases: dict
    sigma: np.ndarray
    basis: np.ndarray
    clean: np.ndarray

    def residual(self, v):
        return v - self.basis @ (self.basis.T @ v)

    def evaluate(self, phase, shifts):
        mat = dip(phase[:, None] - np.asarray(shifts)[None, :], self.o)
        z = self.residual(mat / self.sigma[:, None])
        return np.vstack([self.clean @ z, np.einsum("ij,ij->j", z, z)])

    def sweep(self):
        return np.stack([self.evaluate(self.phases[k], STEP) for k in CLOCKS])

    def depth(self, phase):
        a, b = self.evaluate(phase, [0])[:, 0]
        return a / b, 1 / np.sqrt(b), a / np.sqrt(b)


def prepare(df, key="flux", variant="main", o=None):
    """Clip gross errors and build an orthonormal basis in whitened space."""
    if o is None:
        o = targets().loc[TIC]
    z = df[key].to_numpy()
    z = z / med(z)
    loc, sigma = estimate_noise(z)
    use = np.isfinite(z) & (abs(z - loc) <= 5 * sigma) & (loc > 0.65) & (loc < 1.35) & (sigma < 0.1)
    if "listed" in df:
        use &= ~df.listed.to_numpy(dtype=bool)
    if use.sum() < 100:
        raise ValueError(f"Too few exposures ({use.sum()})")
    d = df[use].copy()
    t = d.btjd.to_numpy()
    sigma = sigma[use]
    obs = 1 - z[use]
    design = controls(t, d.x.to_numpy(), d.y.to_numpy(), o, variant)
    left, s, vt = np.linalg.svd(design / sigma[:, None], full_matrices=False)
    basis = left[:, s > s[0] * 1e-9]
    y = obs / sigma
    clean = y - basis @ (basis.T @ y)
    return Curve(o, d, phases(o, t), sigma, basis, clean)


def trial(name, star=SCIENCE):
    r = table(name + "-pos", WORK)
    p = table(name + "-fit", WORK)
    d = (
        p[p.star == star]
        .merge(r[["file", "btjd"]], on="file", validate="one_to_one")
        .sort_values("btjd")
    )
    for key in ("flux", "aperture"):
        c = prepare(d, key)
        print(name, key, star, len(c.data), "scatter", round(100 * mad(c.clean * c.sigma), 3))
        for label, q in c.phases.items():
            a, b = c.evaluate(q, STEP)
            z = a / np.sqrt(b)
            best = np.argmax(z)
            print(
                label,
                "depth %",
                round(100 * a[0] / b[0], 2),
                "±",
                round(100 / np.sqrt(b[0]), 2),
                "score",
                round(z[0], 2),
                "rank",
                sum(z > z[0]) + 1,
                "max",
                round(z.max(), 2),
                "phase",
                (best + 180) % 360 - 180,
            )


if __name__ == "__main__":
    import argparse

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("name")
    parser.add_argument("--star", type=int, default=int(SCIENCE))
    args = parser.parse_args()
    trial(args.name, args.star)
