"""Compare two rapidly moving spectra against the one-fast, one-slow interpretation."""

import argparse
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.optimize import minimize

from . import comparison_profiles, gaia_profiles
from .core import DAY, PRIMARY, RESULTS, table, write_csv
from .line_templates import basis, projected
from .orbit import PARAM


def derivatives(d, p, third):
    k, a, k2 = p[:3]
    f = d.peak + p[-1] / d.span
    z = d.delay / DAY
    dt = d.t - d.origin - a * z
    theta = 2 * np.pi * f * dt + p[-2]
    u = np.sin(theta)
    v = d.sample.v
    m = np.zeros((2 + int(third), len(u), len(p) + 1))
    for j, (amp, col, sign) in enumerate([(k, 1, 1.0), (-k2, 3, -1.0)]):
        turn = amp * np.cos(theta)
        m[j, :, 0] = amp * u + a * v
        m[j, :, col] = sign * u
        m[j, :, 2] = v - 2 * np.pi * turn * f * z
        m[j, :, -2] = turn
        m[j, :, -1] = 2 * np.pi * turn * dt / d.span
    if third:
        m[2, :, 0] = p[3] * v
        m[2, :, 4] = v
    return m


def objective(d, p, third):
    m = derivatives(d, p, third)
    val, grad, b = projected(d.sample, m, np.r_[1.0, np.zeros_like(p)], 1.0)
    return val, grad[1:], b


def fit(d, third):
    phi = gaia_profiles.signed_phase(d)
    bounds = (
        [(4.0, 185.0), (-6.0, 6.0), (8.0, 330.0)]
        + ([(-9.0, 9.0)] if third else [])
        + [(phi - np.pi, phi + np.pi), (-0.5, 0.5)]
    )
    scale = np.array([30.0, 2.0, 45.0] + ([2.0] if third else []) + [0.3, 0.13])

    def cost(y):
        loss, g, _ = objective(d, y * scale, third)
        return loss, g * scale

    attempts = []
    for k, a, k2, b in [
        (40.0, 1.0, 110.0, -4.0),
        (100.0, -1.5, 180.0, 1.5),
        (65.0, 2.5, 240.0, -6.0),
        (65.0, -2.5, 65.0, 6.0),
    ]:
        initial = [k, a, k2] + ([b] if third else []) + [phi, 0.0]
        out = minimize(
            cost,
            initial / scale,
            jac=True,
            method="L-BFGS-B",
            bounds=np.array(bounds) / scale[:, None],
            options={"ftol": 1.0e-11, "maxiter": 220},
        )
        if out.success:
            attempts.append(out)
    if not attempts:
        raise ArithmeticError("No converged fit")
    q = min(attempts, key=lambda x: x.fun).x
    p = q * scale
    edge = np.any(np.min(abs(p[:, None] - np.array(bounds)), axis=1) < 0.001)
    return p, objective(d, p, third)[2], edge


def loss(test, p, b, third):
    m = derivatives(test, p, third)
    d = test.sample
    x = basis(d, m, np.r_[1.0, np.zeros_like(p)])
    prediction = np.exp(-0.5 * x * x) @ b[:, None]
    residual = d.residualize(d.data[..., None] - prediction)[..., 0]
    return (d.weight * residual**2).sum(axis=(0, 2))


def describe(d, tic, p, third, edge, excluded):
    return dict(
        tic=tic,
        model="three" if third else "inner",
        excluded=excluded,
        n=len(d.t),
        K=p[0],
        K2=p[2],
        A=p[1],
        B=p[3] if third else np.nan,
        period=1 / (d.peak + p[-1] / d.span),
        phase=p[-2] % (2 * np.pi),
        boundary=edge,
    )


def evaluate(tic, d, reference, third):
    base = reference[(reference.tic == tic) & (reference["mask"] == "all")]

    def losses(name):
        a = base[base.model == name]
        if not np.array_equal(a.transit_id.astype("int64"), d.ids):
            raise ValueError("Wrong transit order")
        return a.loss.to_numpy()

    single = losses("one")
    outer = losses("outer")
    p, b, edge = fit(d, third)
    row = describe(d, tic, p, third, edge, -1)
    errors = np.empty(len(single))
    folds = []
    for g in np.unique(d.group):
        test = d.group == g
        train = d.subset(~test)
        params, weights, boundary = fit(train, third)
        errors[test] = loss(d.subset(test), params, weights, third)
        folds.append(describe(train, tic, params, third, boundary, g))
    for name, compare in [("one", single), ("outer", outer)]:
        delta = compare - errors
        row[name + "_gain_pct"] = 100 * delta.sum() / compare.sum()
        row[name + "_better"] = sum(np.bincount(d.group, weights=delta) > 0)
    row["fold_limits"] = sum(f["boundary"] for f in folds)
    row["groups"] = len(folds)
    row["cv_loss"] = errors.sum()
    row["low"] = min(f["A"] for f in folds)
    row["high"] = max(f["A"] for f in folds)
    print(
        tic,
        row["model"],
        np.round(p[:-2], 2),
        round(row["one_gain_pct"], 2),
        round(row["outer_gain_pct"], 2),
        int(edge),
        row["fold_limits"],
        flush=True,
    )
    return [row, *folds]


def analyze(folder):
    all_visits = pd.concat([table("gaia-profile-visits", folder), table("comparison-speeds", folder)])
    samples = {tic: gaia_profiles.inputs(tic, False) for tic in PRIMARY}
    for tic, o in comparison_profiles.sample()[list(PARAM)].iterrows():
        samples[tic] = comparison_profiles.inputs(tic, o)
    rows = []
    for tic, d in samples.items():
        for third in (False, True):
            rows.extend(evaluate(tic, d, all_visits, third))
    write_csv(pd.DataFrame(rows), folder / "component-check.csv")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=RESULTS)
    analyze(parser.parse_args().out)
