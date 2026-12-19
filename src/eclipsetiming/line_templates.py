"""Predict calcium-region spectra with smooth empirical component shapes on the native grid."""

import argparse
from dataclasses import dataclass
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.optimize import minimize

from .core import DERIVED, PRIMARY, RESULTS, C, table, targets, write_csv
from .ground import predict_phases
from .line_power import gaussian, indicators
from .orbit import solve
from .spectra import CA, WAVE, Spectra, clock
from .spectral_tests import blocks

ATOMS = np.arange(-180, 181, 30)
SIGMA = 30.0
MODES = {
    "one": ("K", "A"),
    "static": ("K", "A"),
    "binary": ("K", "A", "K2"),
    "outer": ("K", "A", "B"),
    "timing": ("K", "A", "B"),
    "reverse": ("K", "A", "B"),
}
BORDERS = {"K": (4.0, 185.0), "A": (-6.0, 6.0), "B": (-9.0, 9.0), "K2": (8.0, 330.0)}
VARIANTS = {
    "base": (300, 1.0),
    "weak": (300, 0.1),
    "strong": (300, 10.0),
    "linear": (300, 1.0),
    "small": (225, 1.0),
    "large": (375, 1.0),
}


@dataclass
class Sample:
    index: np.ndarray
    u: np.ndarray
    v: np.ndarray
    speed: np.ndarray
    data: np.ndarray
    weight: np.ndarray
    continuum: np.ndarray
    left_inverse: np.ndarray

    def subset(self, take):
        return Sample(
            self.index,
            self.u[take],
            self.v[take],
            self.speed,
            self.data[:, take],
            self.weight[:, take],
            self.continuum,
            self.left_inverse[:, take],
        )

    def residualize(self, x):
        return x - self.continuum @ (self.left_inverse @ x)


def prepare(sp, u, v, window=300):
    speed = C * (WAVE[None, :] / CA[:, None] - 1)
    count = int(np.max((abs(speed) < window).sum(axis=1)))
    ix = np.sort(np.argsort(abs(speed), axis=1)[:, :count], axis=1)
    speed = np.take_along_axis(speed, ix, axis=1)[:, None, :]
    y = (1 - sp.flux[:, ix]).transpose(1, 0, 2)
    mask = (abs(speed) < window) & np.isfinite(y)
    noise = np.nanmedian(sp.noise, axis=1)
    weight = mask * (np.median(noise) / noise)[None, :, None] ** 2
    base = np.stack([np.ones_like(speed), speed / window], axis=-1)
    # An absent line (or one with only two points) cannot constrain a
    # profile after removing a free constant and slope. Keep the other lines.
    empty = mask.sum(axis=-1) <= 2
    weight[empty] = 0.0
    bt = (base * weight[..., None]).swapaxes(-1, -2)
    gram = bt @ base
    gram[empty] = np.eye(2)
    inv = np.linalg.solve(gram, bt)
    return Sample(ix, u, v, speed, np.nan_to_num(y), weight, base, inv)


def paths(d, model):
    keys = MODES[model]
    count = 1 if model == "one" else 2
    m = np.zeros((count, len(d.v), len(keys)))
    m[0, :, 0] = d.u
    m[0, :, 1] = d.v
    if "B" in keys:
        m[1, :, 2] = d.v
    if "K2" in keys:
        m[1, :, 1] = d.v
        m[1, :, 2] = -d.u
    return m


def basis(d, m, p):
    centre = m @ p
    x = (d.speed[:, :, :, None, None] - centre.T[None, :, None, :, None] - ATOMS) / SIGMA
    return x.reshape(*x.shape[:3], -1)


def projected(d, m, p, penalty):
    z = basis(d, m, p)
    raw = np.exp(-0.5 * z * z)
    x = d.residualize(raw)
    target = d.residualize(d.data[..., None])[..., 0]
    w = (x * d.weight[..., None]).reshape(len(CA), -1, x.shape[-1]).swapaxes(1, 2)
    xx = x.reshape(len(CA), -1, x.shape[-1])
    y = target.reshape(len(CA), -1, 1)
    b = np.linalg.solve(w @ xx + penalty * np.eye(x.shape[-1]), w @ y)
    residual = (xx @ b - y).reshape(target.shape)
    wr = residual * d.weight
    objective = np.sum(wr * residual) + penalty * np.sum(b * b)
    # The continuum is orthogonal to the weighted residual. Its derivative cancels.
    local = raw * z * (b[:, None, None, :, 0] / SIGMA)
    grad = (
        (2 * wr[..., None] * local).sum(axis=(0, 2)).reshape(len(d.u), len(m), len(ATOMS)).sum(axis=-1)
    )
    return objective, np.einsum("ec,cep->p", grad, m), b


def fit(d, model, alpha, penalty=1.0):
    keys = MODES[model]
    m = paths(d, model)
    scale = np.array([30 if key.startswith("K") else 2.0 for key in keys])
    bounds = dict(BORDERS)
    forced = {"timing": alpha, "reverse": -alpha}.get(model)
    if forced is not None:
        bounds["A"] = (forced, forced)
    limits = np.array([bounds[k] for k in keys]) / scale[:, None]

    def objective(p):
        value, grad, _ = projected(d, m, p * scale, penalty)
        return value, grad * scale

    solutions = []
    for k, a, b, k2 in [(40.0, 1.0, -4.0, 110.0), (100.0, -1.5, 1.5, 180.0), (62.0, 2.5, -6.0, 240.0)]:
        mapping = {"K": k, "A": a if forced is None else forced, "B": b, "K2": k2}
        start = np.array([mapping[q] for q in keys]) / scale
        fit = minimize(
            objective,
            start,
            jac=True,
            method="L-BFGS-B",
            bounds=limits,
            options=dict(ftol=1.0e-10, gtol=1.0e-6, maxiter=160),
        )
        if fit.success:
            solutions.append(fit)
    if not solutions:
        raise ArithmeticError("No converged fits")
    chosen = min(solutions, key=lambda r: r.fun)
    p = chosen.x * scale
    return p, projected(d, m, p, penalty)[2]


def predict(d, model, p, coeff):
    raw = np.exp(-0.5 * basis(d, paths(d, model), p) ** 2)
    signal = (raw @ coeff[:, None])[:, :, :, 0]
    error = d.residualize((d.data - signal)[..., None])[..., 0]
    loss = (d.weight * error**2).sum(axis=(0, 2))
    return signal, loss


def profiles(tic, variant="base"):
    o = targets().loc[tic]
    events = table("events", DERIVED)
    sp = Spectra.load(tic)
    phase, v, alpha = clock(o, sp.t, events)
    if variant == "linear":
        phase = 2 * np.pi * predict_phases(o, sp.t, events)[0]
    window, penalty = VARIANTS[variant]
    return sp, prepare(sp, -np.sin(phase), v, window), alpha, penalty


def line_widths(sp, d, profile):
    spectra = np.ones_like(sp.flux)
    for i, indices in enumerate(d.index):
        spectra[:, indices] = 1 - profile[i]
    spectra[~np.isfinite(sp.flux)] = np.nan
    _, widths = gaussian(spectra, 300)
    return widths


def evaluate(tic, variant, mask=None):
    sp, d, alpha, penalty = profiles(tic, variant)
    g = blocks(sp.t)
    if mask is not None:
        d = d.subset(mask)
        g = g[mask]
        sp = Spectra(**{k: v[mask] for k, v in vars(sp).items()})
        variant = "valid"
    rows = []
    details = []
    measures = []
    coefficients = []
    for model in MODES if variant in ("base", "valid") else ("one", "outer", "timing", "reverse"):
        keys = MODES[model]
        yh = np.empty_like(d.data)
        loss = np.empty(len(g))
        folds = []
        p, coeff = fit(d, model, alpha, penalty)
        for group in np.unique(g):
            test = g == group
            estimate, b = fit(d.subset(~test), model, alpha, penalty)
            pred, score = predict(d.subset(test), model, estimate, b)
            yh[:, test] = pred
            loss[test] = score
            folds.append(estimate)
        if model == "one":
            reference = loss
        improvement = reference - loss
        gain = np.bincount(g, weights=improvement)
        result = dict(tic=tic, variant=variant, model=model)
        info = dict(
            **result,
            n=len(g),
            gain_pct=100 * improvement.sum() / reference.sum(),
            improved=sum(gain > 0),
            cv_sse=loss.sum(),
            **dict(zip(keys, p, strict=True)),
            A_min=np.min(folds, axis=0)[1],
            A_max=np.max(folds, axis=0)[1],
        )
        for group, beta in zip(np.unique(g), folds, strict=True):
            take = g == group
            details.append(
                dict(
                    **result,
                    group=group,
                    n=sum(take),
                    gain=gain[group],
                    gain_pct=100 * gain[group] / reference[take].sum(),
                    **dict(zip(keys, beta, strict=True)),
                )
            )
        if variant in ("base", "valid"):
            for j, b in enumerate(coeff):
                for i, value in enumerate(b[:, 0]):
                    coefficients.append(
                        dict(
                            **result,
                            line=j,
                            component=i // len(ATOMS),
                            centre=ATOMS[i % len(ATOMS)],
                            coefficient=value,
                        )
                    )
            widths = line_widths(sp, d, yh)
            x = indicators(d.u, d.v)
            info["width_cross"] = solve(x, widths**2)[-1]
            for i, tid in enumerate(sp.transit):
                measures.append(
                    dict(
                        **result,
                        transit_id=tid,
                        group=g[i],
                        width=widths[i],
                        rss=loss[i],
                        gain=improvement[i],
                    )
                )
        rows.append(info)
        print(
            tic,
            variant,
            model,
            round(info["gain_pct"], 3),
            sum(gain > 0),
            np.round(p, 3),
            round(info.get("width_cross", np.nan), 2),
            flush=True,
        )
    return rows, details, measures, coefficients


def analyze(folder):
    products = [evaluate(tic, variant) for variant in VARIANTS for tic in PRIMARY]
    write_products(products, folder)


def write_products(products, folder, prefix="line"):
    for i, key in enumerate(("templates", "blocks", "widths", "atoms")):
        df = pd.DataFrame([row for item in products for row in item[i]])
        write_csv(df, folder / f"{prefix}-{key}.csv")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=RESULTS)
    analyze(parser.parse_args().out)
