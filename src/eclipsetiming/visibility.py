"""Does the 24-hour wave of TIC 289095474 lose amplitude during either eclipse?"""

import argparse
from pathlib import Path

import numpy as np
import pandas as pd

from .core import DERIVED, RESULTS, table, targets, write_csv
from .ground import predict_phases
from .orbit import solve, summaries
from .oscillation import TIC, basis, lightcurves, out_of_eclipse, sincos
from .tess import profile
from .timing import groups, trapezoid

INJECT = (0.727, 0.803, 0.876, 1.054, 1.281, 1.442, 1.574, 1.783)
LABELS = ("deep", "deep90", "shallow", "shallow90")
VARIANTS = ("eclipse", "control", "drift", "narrow", "wide", "instant", "lower_order", "higher_order")


def offset(q, c):
    return (q - c + 0.5) % 1 - 0.5


def local_wave(t, q, y, w, o):
    outside = out_of_eclipse(q, o)
    x = np.column_stack([basis(t, q, 4), w])
    return solve(x[outside], y[outside])[-2:]


def nuisance(t, q, w, dt, sigma, variant):
    n = {"lower_order": 18, "higher_order": 32}.get(variant, 25)
    u = (t - t.mean()) / 12
    terms = [basis(t, q, n), w, u[:, None] * w]
    if variant == "drift":
        for center in (0, 0.5):
            z = offset(q, center)
            p = profile(z, sigma, dt)
            grad = profile(z + 0.0001, sigma, dt) - profile(z - 0.0001, sigma, dt)
            terms.extend([u * grad, u * p])
    return np.column_stack(terms)


def signal(q, w, coef, dt, sigma, variant):
    width = sigma * {"narrow": 0.8, "wide": 1.2}.get(variant, 1.0)
    # The minus sign means a positive fitted number denotes suppression.
    component = -w @ np.array([[coef[0], -coef[1]], [coef[1], coef[0]]])
    terms = []
    for center in (0.25, 0.75) if variant == "control" else (0, 0.5):
        z = offset(q, center)
        p = np.exp(-0.5 * (z / width) ** 2) if variant == "instant" else profile(z, width, dt)
        terms.append(p[:, None] * component)
    return np.column_stack(terms)


def sector(t, q, y, o, freq, variant):
    w = sincos(t, freq)
    coef = local_wave(t, q, y, w, o)
    dt = np.median(np.diff(t)) / o.inner_days
    base = nuisance(t, q, w, dt, o.sigma_phase, variant)
    x = signal(q, w, coef, dt, o.sigma_phase, variant)
    both = np.column_stack([x, y])
    residual = both - base @ solve(base, both)
    return residual.T @ residual / len(t), coef


def fit(m):
    return np.linalg.solve(m[..., :-1, :-1], m[..., :-1, -1:])[..., 0]


def gain(m, b):
    return 2 * m[-1, :-1] @ b - b @ m[:-1, :-1] @ b


def combine(stats, draw):
    a = np.stack(stats)
    total = a.sum(axis=0)
    b = fit(total)
    folds = fit(total - a)
    improvements = np.array([gain(m, coef) for m, coef in zip(a, folds, strict=True)])
    predictions = fit(a[draw].sum(axis=1))
    detail = []
    for i, key in enumerate(LABELS):
        lo, hi = np.quantile(predictions[:, i], [0.025, 0.975])
        alone = np.zeros_like(folds)
        alone[:, i] = folds[:, i]
        isolated = np.array([gain(m, c) for m, c in zip(a, alone, strict=True)])
        detail.append(
            dict(
                term=key,
                fraction=b[i],
                omit_min=folds[:, i].min(),
                omit_max=folds[:, i].max(),
                bootstrap_lo=lo,
                bootstrap_hi=hi,
                individual_gain_pct=100 * isolated.sum() / total[-1, -1],
                individual_better=sum(isolated > 0),
                joint_gain_pct=100 * improvements.sum() / total[-1, -1],
                joint_better=sum(improvements > 0),
            )
        )
    return detail, folds, improvements


def injected(t, q, y, o, freq, coefficient):
    original = y - sincos(t, freq) @ coefficient
    width = o.sigma_phase
    duration = np.median(np.diff(t)) / o.inner_days
    shapes = [np.zeros_like(q)] + [
        0.2 * trapezoid(offset(q, c), 0.004, 2.35482 * width - 0.008, duration) for c in (0, 0.5)
    ]
    for i, f in enumerate(INJECT):
        wave = sincos(t, f) @ (0.125 * np.array([np.cos(0.7 * i), np.sin(0.7 * i)]))
        for name, hidden in zip(("none", "deep", "shallow"), shapes, strict=True):
            fake = original + wave * (1.0 - hidden)
            yield (f, name), sector(t, q, fake, o, f, "eclipse")[0]


def analyze(folder):
    events = table("events", DERIVED)
    o = targets().loc[TIC]
    s = summaries(events, TIC)
    g = groups(o, s.cycle.to_numpy())
    sectors = dict(zip(s.index, g, strict=True))
    freq = table("variation-peaks", folder).query("series=='custom' and rank==1").peak_day.item()
    obs: dict = {}
    fake: dict = {}
    rows = []
    for sec, kind, t, y in lightcurves(o, events):
        q = predict_phases(o, t, events)[1]
        for variant in VARIANTS if kind == "custom" else VARIANTS[:3]:
            m, wave = sector(t, q, y, o, freq, variant)
            obs.setdefault((kind, variant), np.zeros((len(np.unique(g)), 5, 5)))[sectors[sec]] += m
            if variant == "eclipse":
                rows.append(
                    dict(
                        sector=sec,
                        series=kind,
                        group=sectors[sec],
                        n=len(y),
                        sine_pct=wave[0],
                        cosine_pct=wave[1],
                        amp_pct=np.linalg.norm(wave),
                        **dict(zip(LABELS, fit(m), strict=True)),
                    )
                )
                if kind == "custom":
                    for key, a in injected(t, q, y, o, freq, wave):
                        fake.setdefault(key, np.zeros((5, 5)))[:] += a
    rng = np.random.default_rng(14092026)
    draw = rng.integers(0, len(np.unique(g)), size=(5000, len(np.unique(g))))
    summary: list[dict] = []
    detail = []
    for (kind, variant), a in obs.items():
        result, folds, gains = combine(a, draw)
        summary.extend(dict(series=kind, variant=variant, **r) for r in result)
        for i, x in enumerate(folds):
            detail.append(
                dict(
                    series=kind,
                    variant=variant,
                    omitted=i,
                    sectors=" ".join(map(str, s.index[g == i])),
                    **dict(zip(LABELS, x, strict=True)),
                    gain_pct=100 * gains[i] / a[i, -1, -1],
                )
            )
    controls = [
        dict(freq_day=key[0], hidden=key[1], **dict(zip(LABELS, fit(m), strict=True)))
        for key, m in fake.items()
    ]
    output = pd.DataFrame(summary)
    print(
        output[(output.series == "custom") | (output.variant == "eclipse")]
        .query("term=='deep' or term=='shallow'")
        .round(4)
        .to_string(index=False)
    )
    print(
        pd.DataFrame(controls)
        .groupby("hidden")[["deep", "shallow"]]
        .agg(["mean", "std", "min", "max"])
        .round(4)
    )
    write_csv(output, folder / "visibility.csv")
    write_csv(pd.DataFrame(rows), folder / "visibility-sectors.csv")
    write_csv(pd.DataFrame(detail), folder / "visibility-folds.csv")
    write_csv(pd.DataFrame(controls), folder / "visibility-injections.csv")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=RESULTS)
    analyze(parser.parse_args().out)
