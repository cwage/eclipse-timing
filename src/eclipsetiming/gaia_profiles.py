"""Fit a fast clock and its slower spectral drift with Gaia-only numerical inputs."""

import argparse
from dataclasses import dataclass
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.optimize import minimize

from .core import DAY, DERIVED, RESULTS, table, write_csv
from .line_templates import Sample, predict, prepare, projected
from .orbit import orbit, solve
from .spectra import Spectra, search
from .spectral_tests import blocks

IDENTIFIERS = {360951739: "5789193535043024256", 289095474: "560038622728260864"}
VARIANTS = {"one": (False, True), "outer": (True, True), "no_delay": (True, False)}


@dataclass
class Series:
    sample: Sample
    t: np.ndarray
    delay: np.ndarray
    group: np.ndarray
    ids: np.ndarray
    velocity: np.ndarray
    origin: float
    span: float
    peak: float

    def subset(self, i):
        return Series(
            self.sample.subset(i),
            self.t[i],
            self.delay[i],
            self.group[i],
            self.ids[i],
            self.velocity[i],
            self.origin,
            self.span,
            self.peak,
        )


def inputs(tic, valid_only):
    # Keep the orbital inputs physically separate from the file containing TESS elements.
    nss = table("nss", DERIVED)
    source = nss[(nss.source_id == IDENTIFIERS[tic]) & (nss.solution_type == "Orbital")]
    if len(source) != 1:
        raise ValueError("No unique Gaia orbital solution")
    sp = Spectra.load(tic)
    valid = table("gaia-width", DERIVED)
    valid = valid[valid.tic == tic]
    if not np.array_equal(sp.transit, valid.transit_id.astype("int64")):
        raise ValueError("Transits do not match")
    keep = valid.valid.to_numpy() if valid_only else np.ones(len(sp.t), dtype=bool)
    dt, v = orbit(source.iloc[0], sp.t)
    data = prepare(sp, np.zeros(len(sp.t)), v)
    peak = 1 / search(sp.t[keep], sp.v[keep])[0]
    return Series(
        data,
        sp.t,
        dt,
        blocks(sp.t),
        sp.transit,
        sp.v,
        float(sp.t[keep].mean()),
        float(np.ptp(sp.t[keep])),
        peak,
    ).subset(keep)


def signed_phase(data):
    phi = 2 * np.pi * data.peak * (data.t - data.origin)
    x = np.column_stack([np.ones(len(phi)), np.sin(phi), np.cos(phi), data.sample.v])
    beta = solve(x, data.velocity)
    return np.arctan2(beta[2], beta[1])


def velocities(d, mode, p):
    """First column is actual speed, remaining columns are the analytic partial derivatives."""
    two, correct = VARIANTS[mode]
    k, a = p[:2]
    freq = d.peak + p[-1] / d.span
    delay = d.delay / DAY if correct else np.zeros_like(d.delay)
    dt = d.t - d.origin - a * delay
    theta = 2 * np.pi * freq * dt + p[-2]
    u = np.sin(theta)
    turn = 2 * np.pi * k * np.cos(theta)
    v = d.sample.v
    matrix = np.zeros((2 if two else 1, len(u), len(p) + 1))
    matrix[0, :, 0] = k * u + a * v
    matrix[0, :, 1] = u
    matrix[0, :, 2] = v - turn * freq * delay
    matrix[0, :, -2] = turn / (2 * np.pi)
    matrix[0, :, -1] = turn * dt / d.span
    if two:
        matrix[1, :, 0] = p[2] * v
        matrix[1, :, 3] = v
    return matrix


def objective(d, mode, p):
    m = velocities(d, mode, p)
    fixed = np.r_[1.0, np.zeros_like(p)]
    value, gradient, b = projected(d.sample, m, fixed, 1.0)
    return value, gradient[1:], b


def fit(d, mode):
    two = VARIANTS[mode][0]
    mid = signed_phase(d)
    bounds = (
        [(4.0, 185.0), (-6.0, 6.0)]
        + ([(-9.0, 9.0)] if two else [])
        + [(mid - np.pi, mid + np.pi), (-0.5, 0.5)]
    )
    scaling = np.array([30, 2] + ([2] if two else []) + [0.3, 0.13])

    def cost(q):
        loss, g, _ = objective(d, mode, q * scaling)
        return loss, g * scaling

    attempts = []
    for k, a, b in [(40.0, 1.0, -4.0), (100.0, -1.5, 1.5), (65.0, 2.5, -6.0), (65.0, -2.5, 6.0)]:
        initial = [k, a] + ([b] if two else []) + [mid, 0.0]
        result = minimize(
            cost,
            initial / scaling,
            jac=True,
            method="L-BFGS-B",
            bounds=np.array(bounds) / scaling[:, None],
            options={"ftol": 1.0e-11, "maxiter": 220},
        )
        if result.success:
            attempts.append(result)
    if not attempts:
        raise ArithmeticError("No converged Gaia-only fits")
    p = min(attempts, key=lambda r: r.fun).x * scaling
    b = objective(d, mode, p)[2]
    return p, b


def forecast(test, mode, p, b):
    # Compute the fast sine from the fitted period and the Gaia trajectory only.
    shifts = velocities(test, mode, p)
    d = test.sample
    s = Sample(d.index, shifts[0, :, 1], d.v, d.speed, d.data, d.weight, d.continuum, d.left_inverse)
    _, loss = predict(s, "one" if len(shifts) == 1 else "outer", p[:-2], b)
    return shifts, loss


def describe(tic, mode, mask, group, d, p):
    ratio = 1 / (d.peak + p[-1] / d.span)
    n = len(d.t)
    edges = bool(
        abs(p[-1]) > 0.49999
        or abs(p[1]) > 5.999
        or p[0] < 4.001
        or p[0] > 184.999
        or (len(p) > 4 and abs(p[2]) > 8.999)
    )
    return dict(
        tic=tic,
        mask=mask,
        model=mode,
        excluded=group,
        n=n,
        peak_period=1 / d.peak,
        period=ratio,
        origin=d.origin,
        phase_rad=p[-2] % (2 * np.pi),
        K=p[0],
        A=p[1],
        B=p[2] if len(p) > 4 else np.nan,
        at_boundary=edges,
    )


def evaluate(tic, valid):
    d = inputs(tic, valid)
    return evaluate_series(tic, d, valid)


def evaluate_series(tic, d, valid):
    rows = []
    visits = []
    mask = "valid" if valid else "all"
    for mode in VARIANTS:
        p, b = fit(d, mode)
        row = describe(tic, mode, mask, -1, d, p)
        full, _ = forecast(d, mode, p, b)
        prediction = np.empty_like(full[:, :, 0])
        loss = np.empty(len(d.t))
        folds = []
        for group in np.unique(d.group):
            test = d.group == group
            train = d.subset(~test)
            q, coeff = fit(train, mode)
            info = describe(tic, mode, mask, group, train, q)
            z, loss[test] = forecast(d.subset(test), mode, q, coeff)
            prediction[:, test] = z[:, :, 0]
            folds.append(info)
        if mode == "one":
            reference = loss
        gain = np.bincount(d.group, weights=reference - loss)
        row.update(
            gain_pct=100 * (1 - loss.sum() / reference.sum()),
            groups_better=sum(gain > 0),
            low=min(f["A"] for f in folds),
            high=max(f["A"] for f in folds),
        )
        print(
            tic,
            mask,
            mode,
            round(row["period"], 8),
            np.round(p[:-2], 4),
            "range",
            round(row["low"], 3),
            round(row["high"], 3),
            "gain",
            round(row["gain_pct"], 2),
            flush=True,
        )
        rows.extend([row, *folds])
        for i, tid in enumerate(d.ids):
            visits.append(
                dict(
                    tic=tic,
                    mask=mask,
                    model=mode,
                    transit_id=tid,
                    btjd=d.t[i],
                    group=d.group[i],
                    u=full[0, i, 1],
                    v=d.sample.v[i],
                    velocity1=full[0, i, 0],
                    held1=prediction[0, i],
                    velocity2=full[1, i, 0] if len(full) > 1 else np.nan,
                    held2=prediction[1, i] if len(full) > 1 else np.nan,
                    loss=loss[i],
                    gain=reference[i] - loss[i],
                )
            )
    return rows, visits


def analyze(folder):
    products = [evaluate(tic, valid) for valid in (False, True) for tic in IDENTIFIERS]
    for i, name in enumerate(("gaia-profiles", "gaia-profile-visits")):
        write_csv(pd.DataFrame([row for item in products for row in item[i]]), folder / f"{name}.csv")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=RESULTS)
    analyze(parser.parse_args().out)
