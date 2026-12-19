"""Map the response to the other-season wave prediction over the full binary orbit."""

import argparse
from pathlib import Path

import numpy as np
import pandas as pd

from .core import DERIVED, RESULTS, table, targets, write_csv
from .ground import predict_phases
from .orbit import solve
from .oscillation import TIC, lightcurves, sincos
from .visibility import nuisance
from .visibility_local import train

NBIN = 48


def membership(q, dt, n=NBIN):
    """Fractional exposure in each of n equal bins, centred at multiples of a cycle/n."""
    if not 0 < dt < 0.25:
        raise ValueError("Expected a short exposure")
    a = np.remainder(q, 1) * n
    span = dt * n
    first = np.floor(a + 0.5 - span / 2).astype(int)
    y = np.zeros((len(q), n))
    rows = np.arange(len(q))
    for k in range(int(np.ceil(span)) + 1):
        index = first + k
        shared = np.minimum(a + span / 2, index + 0.5) - np.maximum(a - span / 2, index - 0.5)
        y[rows, index % n] = np.maximum(0, shared) / span
    if not np.allclose(y.sum(axis=1), 1.0, atol=1.0e-11):
        raise ValueError("Inexact bin coverage")
    return y


def normal(q, t, y, o, clock):
    _, f, coef = clock
    w = sincos(t, f)
    dt = np.median(np.diff(t)) / o.inner_days
    base = nuisance(t, q, w, dt, o.sigma_phase, "eclipse")
    gate = membership(q, dt)
    signal = w @ coef
    quadrature = w @ np.array([-coef[1], coef[0]])
    a = np.column_stack([-signal[:, None] * gate, -quadrature[:, None] * gate, y])
    z = a - base @ solve(base, a)
    return z.T @ z / len(t)


def coefficients(m, phase):
    """Project the two quadratures onto a chosen phase for every observing season."""
    n = (m.shape[-1] - 1) // 2
    c = np.cos(phase)
    s = np.sin(phase)
    mm = m[:, :n, :n].reshape(len(m), -1)
    nn = m[:, n:-1, n:-1].reshape(len(m), -1)
    both = (m[:, :n, n:-1] + m[:, n:-1, :n]).reshape(len(m), -1)
    a = ((c * c) @ mm + (s * s) @ nn + (s * c) @ both).reshape(-1, n, n)
    v = c @ m[:, :n, -1] + s @ m[:, n:-1, -1]
    # The mean over all bins is absorbed by the two free local wave amplitudes.
    a += np.trace(a, axis1=1, axis2=2)[:, None, None] / (n * n)
    b = np.linalg.solve(a, v[..., None])[..., 0]
    return b - np.mean(b, axis=1, keepdims=True)


def contrast(coeff):
    def around(j):
        return np.mean([np.roll(coeff, k, axis=-1) for k in j], axis=0)

    return around((-1, 0, 1)) - around((-5, -4, -3, 3, 4, 5))


def stats(m, draws=4096):
    zeros = np.zeros((1, len(m)))
    y = coefficients(m, zeros)[0]
    peak = contrast(y)
    folds = np.stack([coefficients(np.delete(m, k, axis=0), zeros[:, :-1])[0] for k in range(len(m))])
    # Ensemble of season rotations with the times, fluxes, fit nuisances and observing windows fixed.
    rng = np.random.default_rng(814224)
    trials = []
    for i in range(0, draws, 128):
        phase = rng.uniform(-np.pi, np.pi, size=(min(draws - i, 128), len(m)))
        trials.append(contrast(coefficients(m, phase)))
    sim = np.concatenate(trials)
    frame = pd.DataFrame(
        dict(
            bin=np.arange(NBIN),
            phase=np.arange(NBIN) / NBIN,
            drop=y,
            min_omit=folds.min(axis=0),
            max_omit=folds.max(axis=0),
            contrast=peak,
            min_omit_contrast=contrast(folds).min(axis=0),
            max_omit_contrast=contrast(folds).max(axis=0),
            rotated_q95=np.quantile(sim, 0.95, axis=0),
            rotations=draws,
            at_least_here=(sim >= peak).sum(axis=0),
            at_least_anywhere=(sim.max(axis=1)[:, None] >= peak).sum(axis=0),
        )
    )
    return frame


def analyze(folder):
    o = targets().loc[TIC]
    events = table("events", DERIVED)
    clocks = train(folder)
    matrices: dict = {}
    for sec, series, t, y in lightcurves(o, events):
        q = predict_phases(o, t, events)[1]
        matrices[series, sec] = normal(q, t, y, o, clocks[sec])
    output = []
    for keep in (True, False):
        for kind in ("custom", "sap", "pdcsap"):
            parts = [s for series, s in matrices if series == kind and (keep or s > 26)]
            labels = sorted({clocks[s][0] for s in parts})
            m = np.stack(
                [np.sum([matrices[kind, s] for s in parts if clocks[s][0] == g], axis=0) for g in labels]
            )
            frame = stats(m)
            output.append(frame.assign(series=kind, with_30min=keep, groups=len(m)))
            print(
                kind,
                keep,
                "peak",
                np.argmax(frame.contrast),
                frame.loc[
                    [0, 12, 24, 36],
                    [
                        "contrast",
                        "min_omit_contrast",
                        "max_omit_contrast",
                        "at_least_here",
                        "at_least_anywhere",
                    ],
                ]
                .round(4)
                .to_string(index=False),
                flush=True,
            )
    write_csv(pd.concat(output, ignore_index=True), folder / "visibility-shape.csv")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=RESULTS)
    analyze(parser.parse_args().out)
