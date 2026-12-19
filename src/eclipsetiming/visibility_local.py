"""Measure the relation between local eclipse depth and the wave predicted from different seasons."""

import argparse
from pathlib import Path

import numpy as np
import pandas as pd

from .core import DERIVED, RESULTS, table, targets, write_csv
from .ground import predict_phases
from .orbit import solve
from .oscillation import TIC, basis, lightcurves, sincos
from .tess import profile
from .timing import trapezoid
from .visibility import INJECT, local_wave, offset

SITES = ("deep", "after_deep", "shallow", "after_shallow")


def train(folder):
    d = table("variation-clocks", folder).set_index("method")
    groups = table("variation-validation", folder)
    output = {}
    for row in groups.itertuples():
        m = d.loc[f"omit_{row.group}"]
        q = 2 * np.pi * m.phase
        coef = m.amp_pct * np.array([np.cos(q), np.sin(q)])
        for s in row.sectors.split():
            output[int(s)] = (row.group, m.frequency_day, coef)
    return output


def project(q, width, dt):
    for i in np.unique(np.rint(q * 4).astype(int)):
        cycle = i / 4
        ix = np.flatnonzero(abs(q - cycle) < 0.1)
        if len(ix) < 7:
            continue
        u = q[ix] - cycle
        if min(abs(u)) > 0.021 or u.min() > -0.045 or u.max() < 0.045:
            continue
        dip = profile(u, width, dt)
        deriv = profile(u + 0.0001, width, dt) - profile(u - 0.0001, width, dt)
        for deg in (1, 2):
            local = np.column_stack([np.polynomial.polynomial.polyvander(u / 0.10, deg), deriv, -dip])
            weight = np.linalg.pinv(local)[-1]
            yield i % 4, cycle, deg, ix, weight


def measurements(o, series, sec, t, q, y, forecast, freq):
    group, trial, coef = forecast
    dt = np.median(np.diff(t)) / o.inner_days
    w = sincos(t, trial) @ coef
    width = o.sigma_phase
    gate = np.column_stack([profile(offset(q, j / 4), width, dt) for j in range(4)])
    # Test injected eclipse shapes that differ from those assumed in the fit.
    tr = np.column_stack(
        [trapezoid(offset(q, j / 4), 0.004, 2.35482 * width - 0.008, dt) for j in range(4)]
    )
    old = sincos(t, freq)
    stripped = y - old @ local_wave(t, q, y, old, o)
    fake = np.column_stack(
        [
            0.125 * sincos(t, f) @ np.array([np.cos(0.7 * i), np.sin(0.7 * i)])
            for i, f in enumerate(INJECT)
        ]
    )
    mat = np.column_stack(
        [
            y - w,
            -gate * w[:, None],
            stripped,
            *[-gate[:, j, None] * fake for j in range(4)],
            *[-tr[:, j, None] * fake for j in range(4)],
        ]
    )
    x = basis(t, q, 25)
    residual = mat - x @ solve(x, mat)
    scalars = []
    controls = []
    for j, n, deg, ix, weight in project(q, width, dt):
        beta = weight @ residual[ix]
        scalars.append(
            dict(
                series=series,
                sector=sec,
                group=group,
                cycle=n,
                site=SITES[j],
                degree=deg,
                n=len(ix),
                depth_pct=beta[0],
                wave_pct=beta[1 + j],
            )
        )
        if deg == 1:
            templates = beta[6:].reshape(2, 4, len(INJECT))
            controls.append((j, beta[5], *templates[:, j]))
    return scalars, controls


def aggregate(d):
    x = d.wave_pct.to_numpy()
    y = d.depth_pct.to_numpy()
    n = len(x)
    return np.array([x @ x, x @ y, y @ y]) / n


def summary(d, labels):
    rows = [aggregate(h) for _, h in d.groupby("sector")]
    a = np.empty((d.group.nunique(), 3))
    for i, (_, group) in enumerate(d.groupby("group")):
        a[i] = np.sum([aggregate(h) for _, h in group.groupby("sector")], axis=0)
    full = np.sum(rows, axis=0)
    slope = full[1] / full[0]
    deleted = full - a
    b = deleted[:, 1] / deleted[:, 0]
    gain = b * (2 * a[:, 1] - b * a[:, 0])
    rng = np.random.default_rng(19122026)
    boot = a[rng.integers(0, len(a), size=(5000, len(a)))].sum(axis=1)
    lo, hi = np.quantile(boot[:, 1] / boot[:, 0], [0.025, 0.975])
    return dict(
        **labels,
        n=len(d),
        sectors=len(rows),
        groups=len(a),
        fraction=slope,
        omit_low=b.min(),
        omit_high=b.max(),
        bootstrap_lo=lo,
        bootstrap_hi=hi,
        cv_gain_pct=100 * gain.sum() / full[-1],
        improved_groups=int(sum(gain > 0)),
        positive_sectors=sum(r[1] > 0 for r in rows),
    )


def calibration(samples):
    out = []
    for series in sorted({k[0] for k in samples}):
        for j, name in enumerate(SITES):
            measures = []
            for (kind, _), rows in samples.items():
                if kind != series:
                    continue
                y, x, z = zip(*[(v, a, b) for site, v, a, b in rows if site == j], strict=True)
                measures.append(
                    np.stack(
                        [
                            np.mean(np.square(x), axis=0),
                            np.mean(np.array(y)[:, None] * x, axis=0),
                            np.mean(np.array(z) * x, axis=0),
                        ]
                    )
                )
            den, observed, added = np.sum(measures, axis=0)
            for f, base, sens in zip(INJECT, observed / den, added / den, strict=True):
                out.append(
                    dict(
                        series=series,
                        site=name,
                        freq_day=f,
                        null=base,
                        dim=base + 0.2 * sens,
                        enhanced=base - 0.2 * sens,
                        response=sens,
                    )
                )
    return pd.DataFrame(out)


def analyze(folder):
    o = targets().loc[TIC]
    events = table("events", DERIVED)
    clocks = train(folder)
    f = table("variation-clocks", folder).iloc[0].frequency_day
    trials = {}
    rows = []
    for sec, series, t, y in lightcurves(o, events):
        q = predict_phases(o, t, events)[1]
        obs, cal = measurements(o, series, sec, t, q, y, clocks[sec], f)
        trials[series, sec] = cal
        rows.extend(obs)
    d = pd.DataFrame(rows)
    summary_rows = []
    for (series, site, degree), frame in d.groupby(["series", "site", "degree"]):
        for old in (True, False):
            use = frame if old else frame[frame.sector > 26]
            labels = dict(series=series, site=site, degree=degree, with_30min=old)
            summary_rows.append(summary(use, labels))
    estimates = pd.DataFrame(summary_rows)
    cal_results = calibration(trials)
    print(estimates[(estimates.degree == 1) & estimates.with_30min].round(4).to_string(index=False))
    print(
        cal_results[cal_results.site == "deep"]
        .groupby("series")[["null", "response"]]
        .agg(["min", "max", "mean"])
        .round(4)
    )
    write_csv(d, folder / "visibility-local-events.csv")
    write_csv(estimates, folder / "visibility-local.csv")
    write_csv(cal_results, folder / "visibility-local-control.csv")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=RESULTS)
    analyze(parser.parse_args().out)
