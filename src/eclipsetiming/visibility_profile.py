"""Separate changes in the centre, width and depth of TIC 289095474's eclipses."""

import argparse
from pathlib import Path

import numpy as np
import pandas as pd

from .core import DERIVED, RESULTS, table, targets, write_csv
from .ground import predict_phases
from .orbit import solve
from .oscillation import TIC, harmonics, lightcurves, sincos
from .visibility import nuisance, offset
from .visibility_local import train

HALF = 0.053
COLUMNS = ("depth", "shift", "width", "depth90", "shift90", "width90")
MODELS = {
    "depth": (0,),
    "shift": (1,),
    "width": (2,),
    "edges": (1, 2),
    "shape": (0, 1, 2),
    "both": tuple(range(6)),
}


def templates(z, dt, half=HALF):
    """Exposure averages of P, -dP/dx and -x dP/dx for x = phase / half."""
    if not dt > 0 or not half > 0:
        raise ValueError("Cadence and half-width must be positive")
    x = np.clip(np.stack([z - dt / 2, z + dt / 2]) / half, -1.0, 1.0)
    root = np.sqrt(1 - x * x)
    primitive = (3 * np.arcsin(x) + x * root * (5 - 2 * x * x)) / 8
    d = (primitive[1] - primitive[0]) * (half / dt)
    a, b = x
    left, right = root**3
    return np.column_stack([d, (left - right) * (half / dt), d + (a * left - b * right) * (half / dt)])


def regressors(t, z, dt, period, clock, instant):
    _, f, c = clock
    reference = t if instant else t - z * period
    wave = sincos(reference, f) @ np.array([[c[0], -c[1]], [c[1], c[0]]])
    p = templates(z, dt)
    return np.column_stack([-p * w[:, None] for w in wave.T])


def artificial(t, z, dt, period, clock):
    """A slightly longer profile with rounded shoulders, sampled within each exposure."""
    _, f, c = clock
    w = sincos(t - z * period, f) @ c
    r = (z[:, None] + dt * ((np.arange(60) + 0.5) / 60 - 0.5)) / 0.056
    a = np.minimum(1, abs(r))
    p = (1 - a * a) ** 1.7
    g = 3.4 * r * (1 - a * a) ** 0.7
    return -0.2 * w[:, None] * np.column_stack([v.mean(axis=1) for v in (p, g, r * g)])


def matrix(t, q, y, o, clock, site, variant):
    _, f, c = clock
    w = sincos(t, f)
    dt = np.median(np.diff(t)) / o.inner_days
    z = offset(q, site)
    x = regressors(t, z, dt, o.inner_days, clock, variant == "instant")
    base = nuisance(t, q, w, dt, o.sigma_phase, "drift")
    if variant == "smooth":
        h = harmonics(q, 2)
        base = np.column_stack([base, h * w[:, 0, None], h * w[:, 1, None]])
    if variant == "robust":
        # Reweight only the largest deviations in the original fit of each visit.
        resid = y - base @ solve(base, y)
        mad = np.median(abs(resid - np.median(resid))) * 1.4826
        weights = np.sqrt(np.minimum(1, 4 * mad / np.maximum(abs(resid), 1.0e-9)))
    else:
        weights = np.ones(len(y))
    both = (
        np.column_stack([x, y, artificial(t, z, dt, o.inner_days, clock)])
        if variant == "center"
        else np.column_stack([x, y])
    )
    both = weights[:, None] * both
    base = weights[:, None] * base
    residual = both - base @ solve(base, both)
    return residual.T @ residual / len(t)


def score(m, columns):
    use = list(columns)
    a = m[:, use][:, :, use]
    r = m[:, use, 6]
    total = a.sum(0)
    rhs = r.sum(0)
    b = np.linalg.solve(total, rhs)
    folds = np.linalg.solve(total - a, (rhs - r)[..., None])[..., 0]
    gain = 2 * np.sum(folds * r, axis=1) - np.einsum("ij,ijk,ik->i", folds, a, folds)
    return b, folds, gain


def summarize(m):
    total = m[:, 6, 6].sum()
    rows = []
    for label, use in MODELS.items():
        b, folds, gain = score(m, use)
        row = dict(model=label, improved=(gain > 0).sum(), gain_pct=100 * gain.sum() / total)
        for j, k in enumerate(use):
            name = COLUMNS[k]
            row[name] = b[j]
            row[name + "_lo"] = folds[:, j].min()
            row[name + "_hi"] = folds[:, j].max()
        rows.append(row)
    return rows


def response(m):
    """Measure how much an added synthetic signal changes the fitted coefficients."""
    summed = m.sum(0)
    rows = []
    for label in ("depth", "shape"):
        use = list(MODELS[label])
        shifts = np.linalg.solve(summed[use][:, use], summed[use, 7:])
        for j, name in enumerate(COLUMNS[:3]):
            rows.append(
                dict(
                    model=label,
                    injected=name,
                    value=0.2,
                    **{COLUMNS[k]: shifts[idx, j] for idx, k in enumerate(use)},
                )
            )
    return rows


def analyze(folder):
    o = targets().loc[TIC]
    events = table("events", DERIVED)
    clocks = train(folder)
    by_group: dict = {}
    for sec, kind, t, y in lightcurves(o, events):
        q = predict_phases(o, t, events)[1]
        for site, name in [(0, "deep"), (0.5, "shallow")]:
            for variant in ("center", "instant", "smooth", "robust"):
                key = kind, name, variant
                a = matrix(t, q, y, o, clocks[sec], site, variant)
                by_group.setdefault(key, {})[sec] = a
    rows: list[dict] = []
    trials: list[dict] = []
    for (kind, site, variant), stats in by_group.items():
        for keep in (True, False):
            sectors = [s for s in stats if s > 26 or keep]
            groups = sorted({clocks[s][0] for s in sectors})
            m = np.stack([sum([stats[s] for s in sectors if clocks[s][0] == k]) for k in groups])
            fixed = dict(series=kind, site=site, variant=variant, with_30min=keep, groups=len(m))
            rows.extend({**fixed, **row} for row in summarize(m))
            if variant == "center":
                trials.extend({**fixed, **row} for row in response(m))
    frame = pd.DataFrame(rows)
    for keep in (True, False):
        d = frame[(frame.with_30min == keep) & (frame.site == "deep") & (frame.variant == "center")]
        print(
            d[
                [
                    "series",
                    "model",
                    "groups",
                    "improved",
                    "gain_pct",
                    "depth",
                    "shift",
                    "width",
                    "depth90",
                    "shift90",
                    "width90",
                ]
            ]
            .round(4)
            .to_string(index=False)
        )
    write_csv(frame, folder / "visibility-profile.csv")
    write_csv(pd.DataFrame(trials), folder / "visibility-profile-control.csv")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=RESULTS)
    analyze(parser.parse_args().out)
