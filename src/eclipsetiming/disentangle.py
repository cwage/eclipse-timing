"""Exploratory Fourier separation of moving spectra on a log wavelength grid.

The templates and their continuum levels are not stellar parameters. The fitted
quantities are relative shifts, in km/s. Absolute velocities are unidentifiable.
"""

from dataclasses import dataclass

import numpy as np
from scipy.interpolate import CubicSpline
from scipy.optimize import minimize
from scipy.signal.windows import tukey

from .core import C
from .spectra import WAVE

# Vectors of unknown velocity parameters for different component models.
LIMITS = {"K1": (4.0, 185.0), "K2": (8.0, 330.0), "A": (-4.0, 4.0), "B": (-8.0, 8.0)}
TERMS = {
    "one": ("K1", "A"),
    "two": ("K1", "K2", "A"),
    "slow": ("K1", "A", "B"),
    "three": ("K1", "K2", "A", "B"),
    "static": ("K1", "A"),
}


@dataclass
class Sample:
    t: np.ndarray
    inner: np.ndarray
    outer: np.ndarray
    k: np.ndarray
    y: np.ndarray
    length: int
    step: float

    def subset(self, i):
        return Sample(
            self.t[i], self.inner[i], self.outer[i], self.k, self.y[:, i], self.length, self.step
        )


def prepare(sp, phase, velocity, lo=12, hi=245, interval=(846.25, 869.75), taper=0.08):
    left, right = interval
    good = (WAVE >= left) & (WAVE <= right)
    accepted = np.sum(~np.isfinite(sp.flux[:, good]), axis=1) <= 10
    grid = np.geomspace(left, right, good.sum())
    step = C * np.log(grid[1] / grid[0])
    flux = []
    for row in sp.flux[accepted]:
        ok = np.isfinite(row)
        values = CubicSpline(WAVE[ok], row[ok], extrapolate=False)(grid)
        if not np.isfinite(values).all():
            raise ValueError("Missing edge of band")
        flux.append((values - np.median(values)) * tukey(len(grid), taper))
    y = np.fft.rfft(flux, axis=1, norm="ortho").T[lo:hi]
    k = 2 * np.pi * np.fft.rfftfreq(len(grid), step)[lo:hi]
    return Sample(sp.t[accepted], -np.sin(phase[accepted]), velocity[accepted], k, y, len(grid), step)


def paths(s, model):
    """Velocity derivative per component and parameter. A is the wide-orbit scale."""
    n = len(s.t)
    keys = TERMS[model]
    ns = 1 + int("K2" in keys) + int("B" in keys or model == "static")
    m = np.zeros((ns, n, len(keys)))
    m[0, :, keys.index("K1")] = s.inner
    m[0, :, keys.index("A")] = s.outer
    if "K2" in keys:
        m[1, :, keys.index("K2")] = -s.inner
        m[1, :, keys.index("A")] = s.outer
    if "B" in keys:
        m[-1, :, keys.index("B")] = s.outer
    return m


def mixing(k, m, p):
    # Moving redward by v multiplies the Fourier coefficients by exp(-i k v).
    shift = (m @ p).T
    return np.exp((-1j * k[:, None, None]) * shift[None, :, :])


def decompose(s, m, p, ridge=0.01):
    a = mixing(s.k, m, p)
    h = a.swapaxes(1, 2).conj()
    lhs = h @ a + ridge * np.eye(a.shape[2])
    beta = np.linalg.solve(lhs, h @ s.y[:, :, None])[:, :, 0]
    return a, beta


def value_gradient(p, s, m, ridge=0.01):
    a, b = decompose(s, m, p, ridge)
    terms = a * b[:, None, :]
    residual = terms.sum(axis=-1) - s.y
    score = np.vdot(residual, residual).real + ridge * np.vdot(b, b).real
    response = np.sum((2 * s.k[:, None] * residual.conj())[:, :, None] * terms, axis=0).imag
    return score, np.einsum("ij,jip->p", response, m)


def fit(s, model, initial, fix=None, ridge=0.01):
    """Optimise projected least squares with independent, constant Fourier templates."""
    limits = [(fix[k], fix[k]) if fix and k in fix else LIMITS[k] for k in TERMS[model]]
    scale = np.array([10.0 if k[0] == "K" else 1.0 for k in TERMS[model]])
    bounds = [(a / v, b / v) for (a, b), v in zip(limits, scale, strict=True)]
    m = paths(s, model)

    def fun(x):
        value, grad = value_gradient(x * scale, s, m, ridge)
        return value, grad * scale

    out = minimize(
        fun,
        np.asarray(initial) / scale,
        method="L-BFGS-B",
        jac=True,
        bounds=bounds,
        options={"ftol": 1.0e-10, "maxiter": 160},
    )
    if not out.success:
        raise RuntimeError(out.message)
    return out.fun, out.x * scale


def predict(train, test, model, p, ridge=0.01):
    _, templates = decompose(train, paths(train, model), p, ridge)
    return (mixing(test.k, paths(test, model), p) @ templates[:, :, None])[:, :, 0]


def components(s, model, p):
    _, b = decompose(s, paths(s, model), p)
    out = np.zeros((s.length // 2 + 1, len(b[0])), dtype=complex)
    out[np.rint(s.k * s.length * s.step / (2 * np.pi)).astype(int)] = b
    return np.fft.irfft(out.T, n=s.length, norm="ortho")
