"""Test illustrative spherical eclipse geometries against the observed stacked shapes."""

import argparse
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.optimize import least_squares

from .core import DAY, DERIVED, RESULTS, table, targets, write_csv
from .hi_fetch import TIC
from .hi_wave import robust, sources

NODES, WEIGHTS = np.polynomial.legendre.leggauss(32)
SUB = (np.arange(11) + 0.5) / 11 - 0.5


def blocked(d, k, u):
    """Fraction lost from a unit disk, linear limb darkening and opaque radius k."""
    z = np.asarray(d, dtype=float)
    full = np.clip(k - z, 0.0, 1.0)
    uniform = full**2
    limb = 2 / 3 * (1 - (1 - uniform) ** 1.5)
    left = np.minimum(abs(z - k), 1.0)
    right = np.minimum(z + k, 1.0)
    width = 0.5 * (right - left)
    r = 0.5 * (right + left)[..., None] + width[..., None] * NODES
    cosine = (r * r + z[..., None] ** 2 - k * k) / np.maximum(2 * r * z[..., None], 1.0e-15)
    theta = np.arccos(np.clip(cosine, -1.0, 1.0))
    partial = (
        2 / np.pi * width * ((theta * r * (1 - u + u * np.sqrt(np.maximum(0, 1 - r * r)))) @ WEIGHTS)
    )
    return ((1 - u) * uniform + u * limb + partial) / (1 - u / 3)


def model(sec, dt, period, p, u1=0.55, u2=0.7, dilute=0.0):
    """Orbit measured in units of projected separation a sin i.

    p = R1/(a sin i), R2/R1, minimum separation/R1, disk-mean intensity ratio.
    """
    size, k, impact, ratio = p
    q = (np.asarray(sec)[:, None] + np.asarray(dt) * SUB) * 2 * np.pi / period
    z = np.hypot(impact, np.sin(q) / size)
    primary = blocked(z, k, u1)
    secondary = blocked(z / k, 1 / k, u2)
    area = ratio * k * k
    return (
        100
        * (1 - dilute)
        * np.column_stack([primary.mean(axis=1), area * secondary.mean(axis=1)])
        / (1 + area)
    )


def samples(o, method, t, y, dt, which):
    period = o.inner_days * DAY
    cycles = (t - o.epoch_btjd) / o.inner_days
    if method.startswith("S"):
        visits = table("events", DERIVED)
        visits = visits[(visits.tic == TIC) & (visits.sector == int(method[1:]))]
    else:
        visits = table("hi-k2-events", RESULTS)
        visits = visits[visits.method == method]
    lo, hi, deg = {"local": (0.05, 0.105, 2), "wide": (0.055, 0.165, 4), "short": (0.044, 0.091, 2)}[
        which
    ]
    rows = []
    for ph in [0.0, 0.5]:
        selected = visits[visits.cycle % 1 == ph]
        center = selected.offset_s.median()
        for n in selected.cycle:
            ix = np.flatnonzero(abs(cycles - n) < hi + 0.015)
            x = (cycles[ix] - n) - center / period
            out = (abs(x) >= lo) & (abs(x) <= hi)
            inside = abs(x) < 0.05
            if (
                min(np.sum(out & (x < 0)), np.sum(out & (x > 0))) < 2
                or out.sum() <= deg + 1
                or inside.sum() < 4
            ):
                continue
            if np.min(abs(x)) > 0.012:
                continue
            design = np.polynomial.polynomial.polyvander(x / hi, deg)
            coeff = robust(design[out], y[ix[out]])
            loss = 100 * (1 - y[ix[inside]] / (design[inside] @ coeff))
            rows.append(
                pd.DataFrame(
                    dict(
                        visit=method,
                        baseline=which,
                        cycle=n,
                        phase=ph,
                        cadence=dt * DAY,
                        sec=x[inside] * period,
                        loss=loss,
                    )
                )
            )
    return pd.concat(rows, ignore_index=True)


def binned(tab):
    x = tab.sec.abs().to_numpy()
    groups = tab.groupby(["phase", (x // 250).astype(int)])
    for (ph, idx), g in groups:
        if len(g) < 4:
            continue
        y = g.loss.to_numpy()
        yield dict(
            phase=ph,
            bin=idx,
            sec=g.sec.abs().median(),
            loss=np.median(y),
            scatter=1.4826 * np.median(abs(y - np.median(y))),
            points=len(y),
            events=g.cycle.nunique(),
        )


def fit(frame, period, dt, u1=0.55, u2=0.7, dilute=0.0, fixed=None, ratio_fixed=None):
    x = frame.sec.to_numpy()
    true = frame.loss.to_numpy()
    col = (frame.phase.to_numpy() > 0.25).astype(int)
    index = np.arange(len(frame))

    values = np.array([0.225, 0.37, 0.355, 0.17])
    vary = np.ones(4, dtype=bool)
    for i, param in enumerate([fixed, ratio_fixed]):
        if param is not None:
            values[i] = param
            vary[i] = False

    def unpack(p):
        pars = values.copy()
        pars[vary] = p
        r, k, h, b = pars
        return np.array([r, k, 1 + k - h, b])

    def pred(p):
        return model(x, dt, period, unpack(p), u1, u2, dilute)[index, col]

    def cost(p):
        return (pred(p) - true) * np.where(col == 0, 1.0, 1.25)

    lo = np.array([0.12, 0.12, 0.035, 0.02])
    hi = np.array([0.38, 0.9, 1.0, 0.6])
    starts = [values, np.array([0.218, 0.19, 0.43, 0.14]), np.array([0.235, 0.74, 0.16, 0.15])]
    if ratio_fixed is not None:
        starts = [
            np.array(
                [
                    0.234,
                    ratio_fixed,
                    np.interp(ratio_fixed, [0.18, 0.25, 0.4, 0.8], [0.4, 0.29, 0.22, 0.15]),
                    0.14,
                ]
            )
        ]
    answers = [
        least_squares(cost, p[vary], bounds=(lo[vary], hi[vary]), x_scale="jac", max_nfev=240)
        for p in starts
    ]
    opt = min((a for a in answers if a.success), key=lambda a: a.cost)
    best = unpack(opt.x)
    residual = pred(opt.x) - true
    f1, f2 = model(np.array([0.0]), dt, period, best, u1, u2, dilute)[0]
    a, k, b, ratio = best
    stats = dict(
        ratio_input=ratio_fixed,
        runs=len(answers),
        success=sum(a.success for a in answers),
        worst_trial_pct=max(np.sqrt(2 * a.cost / len(x)) for a in answers),
        r1_a=a,
        k=k,
        impact=b,
        intensity=ratio,
        inclination=np.rad2deg(np.arctan2(1.0, a * b)),
        edge=np.any(abs(opt.active_mask) > 0),
        primary_pct=f1,
        secondary_pct=f2,
        rms_pct=np.sqrt(np.mean(residual**2)),
        deep_rms_pct=np.sqrt(np.mean(residual[col == 0] ** 2)),
        shallow_rms_pct=np.sqrt(np.mean(residual[col == 1] ** 2)),
    )
    return stats, pred(opt.x)


def analyze(o):
    fits = []
    shapes = []
    for name, t, y, dt, _, _ in sources(o):
        u = 0.55 if name.startswith("S") else 0.65
        for baseline in ["local", "wide", "short"]:
            d = samples(o, name, t, y, dt, baseline)
            frame = pd.DataFrame(binned(d))
            cases: list[tuple[float, float, float, float | None]] = [(u, 0.7, 0.0, None)]
            if baseline == "local":
                cases += [
                    (u1, u2, f, None)
                    for u1, u2, f in [
                        (u - 0.2, 0.55, 0.0),
                        (u + 0.2, 0.85, 0.0),
                        (u, 0.7, 0.1),
                        (u, 0.7, 0.25),
                    ]
                ]
                cases += [(u, 0.7, 0.0, float(size)) for size in np.arange(0.17, 0.311, 0.01)]
            for u1, u2, extra, size in cases:
                params, pred = fit(frame, o.inner_days * DAY, dt * DAY, u1, u2, extra, size)
                row = dict(
                    visit=name,
                    baseline=baseline,
                    dt=dt * DAY,
                    u1=u1,
                    u2=u2,
                    dilution=extra,
                    size_input=size,
                    events=d.cycle.nunique(),
                    **params,
                )
                fits.append(row)
                if size is None and u1 == u and extra == 0:
                    shapes.append(frame.assign(visit=name, baseline=baseline, fitted=pred))
            if baseline == "local":
                for k in [0.2, 0.24, 0.28, 0.32, 0.35, 0.38, 0.42, 0.48, 0.55, 0.70, 0.85]:
                    params, _ = fit(frame, o.inner_days * DAY, dt * DAY, u, 0.7, ratio_fixed=k)
                    fits.append(
                        dict(
                            visit=name,
                            baseline=baseline,
                            dt=dt * DAY,
                            u1=u,
                            u2=0.7,
                            dilution=0.0,
                            size_input=None,
                            events=d.cycle.nunique(),
                            **params,
                        )
                    )
    return pd.DataFrame(fits), pd.concat(shapes, ignore_index=True)


def run(out):
    fits, curves = analyze(targets().loc[TIC])
    print(
        fits[fits.size_input.isna() & fits.ratio_input.isna() & (fits.dilution == 0) & (fits.u2 == 0.7)]
        .drop(columns=["size_input", "dt", "u2"])
        .round(4)
        .to_string(index=False)
    )
    write_csv(fits, out / "hi-shape-models.csv")
    write_csv(curves, out / "hi-shape-bins.csv")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out", type=Path, default=RESULTS)
    run(p.parse_args().out)
