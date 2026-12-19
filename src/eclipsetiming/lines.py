"""Profile the calcium triplet directly in detector wavelength bins.

Velocity parameters are shared across the three lines. For each line, eliminate
its offset, slope and two nonnegative absorption depths at every trial. No
velocity catalogue measurements enter the objective.
"""

from dataclasses import dataclass

import numpy as np
from scipy.optimize import minimize

from .core import C
from .spectra import CA, WAVE

BASE = ("gamma", "K1", "A", "s1", "s2")
MODELS = {"co": BASE, "static": BASE, "slow": BASE + ("B",), "pair": BASE + ("K2",)}
LIMITS = {
    "gamma": (-85.0, 85.0),
    "K1": (4.0, 185.0),
    "A": (-6.0, 6.0),
    "s1": (10.0, 140.0),
    "s2": (10.0, 140.0),
    "B": (-9.0, 9.0),
    "K2": (8.0, 330.0),
}


@dataclass
class Lines:
    t: np.ndarray
    u: np.ndarray
    outer: np.ndarray
    v: np.ndarray
    y: np.ndarray
    weight: np.ndarray

    def subset(self, index):
        return Lines(
            self.t[index],
            self.u[index],
            self.outer[index],
            self.v,
            self.y[:, index],
            self.weight[:, index],
        )


def prepare(sp, phase, velocity, window=225.0, omit=None, weighted=True):
    # Leave all wavelength samples on the native grid, padding the shorter windows.
    rest = np.delete(CA, omit) if omit is not None else CA
    v = C * (WAVE[None, :] / rest[:, None] - 1)
    idx = np.argsort(abs(v), axis=1)[:, : int(np.max((abs(v) <= window).sum(axis=1)))]
    speed = np.take_along_axis(v, idx, axis=1)[:, None, :]
    y = (1 - sp.flux[:, idx]).transpose(1, 0, 2)
    w = np.isfinite(y) * (abs(speed) <= window)
    var = np.nanmedian(sp.noise, axis=1) ** 2
    if weighted:
        w = w * (np.median(var) / var)[None, :, None]
    return Lines(sp.t, -np.sin(phase), velocity, speed, np.nan_to_num(y), w.astype(float))


def templates(p, s, model):
    k = MODELS[model]
    vel1 = p[0] + p[1] * s.u + p[2] * s.outer
    if model == "co":
        vel2 = vel1
    elif model == "static":
        vel2 = np.full_like(vel1, p[0])
    elif model == "slow":
        vel2 = p[0] + p[k.index("B")] * s.outer
    else:
        vel2 = p[0] - p[k.index("K2")] * s.u + p[2] * s.outer
    x1 = (s.v - vel1[None, :, None]) / p[3]
    x2 = (s.v - vel2[None, :, None]) / p[4]
    f1 = np.exp(-0.5 * x1 * x1)
    f2 = np.exp(-0.5 * x2 * x2)
    mat = np.stack([np.ones_like(f1), np.broadcast_to(s.v / 225, f1.shape), f1, f2], axis=-1)
    return mat, x1, x2


def nuisance(mat, s):
    x = mat.reshape(len(mat), -1, 4)
    z = s.y.reshape(len(mat), -1, 1)
    xt = (x * s.weight.reshape(len(mat), -1, 1)).swapaxes(1, 2)
    a = xt @ x + 1.0e-8 * np.eye(4)
    b = xt @ z
    beta = np.linalg.solve(a, b)[:, :, 0]
    # Explicit active sets for non-negative absorption on each line.
    for i in np.flatnonzero((beta[:, 2:] < 0).any(axis=1)):
        best = np.inf
        for cols in ([0, 1], [0, 1, 2], [0, 1, 3]):
            c = np.zeros(4)
            c[cols] = np.linalg.solve(a[i][np.ix_(cols, cols)], b[i, cols, 0])
            score = c @ a[i] @ c - 2 * c @ b[i, :, 0]
            if min(c[2:]) >= 0 and score < best:
                best = score
                beta[i] = c
    return beta


def value_gradient(p, s, model):
    mat, x1, x2 = templates(p, s, model)
    b = nuisance(mat, s)
    residual = np.einsum("lnwk,lk->lnw", mat, b) - s.y
    dr = 2 * s.weight * residual
    value = np.sum(residual * dr) * 0.5 + 1.0e-8 * np.sum(b * b)
    g1 = dr * mat[:, :, :, 2] * x1 * b[:, None, None, 2] / p[3]
    g2 = dr * mat[:, :, :, 3] * x2 * b[:, None, None, 3] / p[4]
    h1, h2 = g1.sum((0, 2)), g2.sum((0, 2))
    inner = h1 + h2 if model == "co" else h1
    drift = h1 + h2 if model in ("co", "pair") else h1
    grad = [np.sum(h1 + h2), inner @ s.u, drift @ s.outer, np.sum(g1 * x1), np.sum(g2 * x2)]
    if model == "slow":
        grad.append(h2 @ s.outer)
    if model == "pair":
        grad.append(-h2 @ s.u)
    return value, np.asarray(grad)


def fit(s, model, start, fixed=None):
    keys = MODELS[model]
    scale = np.array([10.0 if k not in ("A", "B") else 1.0 for k in keys])
    bounds = [(fixed[k], fixed[k]) if fixed and k in fixed else LIMITS[k] for k in keys]
    limits = [(a / v, b / v) for (a, b), v in zip(bounds, scale, strict=True)]

    def fun(x):
        val, g = value_gradient(x * scale, s, model)
        return val, g * scale

    sol = minimize(
        fun,
        np.asarray(start) / scale,
        method="L-BFGS-B",
        jac=True,
        bounds=limits,
        options={"ftol": 1.0e-11, "maxiter": 220},
    )
    if not sol.success:
        raise RuntimeError(sol.message)
    return sol.fun, sol.x * scale


def best(s, model, fixed=None):
    guesses = [
        (10.0, 50.0, 1.0, 48.0, 21.0, -2.0, 110.0),
        (0.0, 95.0, -1.0, 65.0, 37.0, 2.0, 180.0),
        (25.0, 60.0, 2.0, 32.0, 65.0, -5.0, 220.0),
    ]
    results = []
    for g in guesses:
        values = dict(zip((*BASE, "B", "K2"), g, strict=True))
        results.append(fit(s, model, [values[k] for k in MODELS[model]], fixed))
    return min(results, key=lambda item: item[0])


def predict(train, test, model, p):
    b = nuisance(templates(p, train, model)[0], train)
    return np.einsum("lnwk,lk->lnw", templates(p, test, model)[0], b)
