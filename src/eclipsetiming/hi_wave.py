"""Separate out-of-eclipse slopes from apparent timing changes in K2 and TESS."""

import argparse
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import spearmanr

from .core import DAY, DERIVED, RESULTS, table, targets, write_csv
from .hi_constant import params
from .hi_fetch import TIC
from .hi_k2 import CADENCE, read
from .hi_k2_cadence import integrate
from .hi_k2_test import flatten, roll_basis
from .hi_leverage import compare_three
from .hi_tess import SECTORS
from .orbit import design, rms
from .tess import fit_window, profile, windows

METHODS = ("sap", "roll", "S45", "S46", "S72")
PHASES = (0.0, 0.5, 0.25, 0.75)
GRID = np.arange(-0.4, 0.405, 0.01)


def sources(o):
    d = read()
    motion = d["motion"]
    u, v = roll_basis(motion)
    yield "sap", d["t"], d["flux"], CADENCE, u, v
    yield "roll", d["t"], flatten(o, d["t"], d["flux"], motion), CADENCE, u, v
    with np.load(DERIVED / "curves.npz", allow_pickle=False) as a:
        for j in SECTORS:
            t, y = a[f"t{TIC}_s{j}"][:, :2].T
            yield f"S{j}", t, y, np.median(np.diff(t)), np.full_like(t, np.nan), np.full_like(t, np.nan)


def harmonics(phase, n):
    a = 2 * np.pi * phase[:, None] * np.arange(1, n + 1)
    return np.column_stack((np.ones(len(a)), np.cos(a), np.sin(a)))


def robust(x, y):
    weights = np.ones(len(y))
    for _ in range(6):
        beta, _, rank, _ = np.linalg.lstsq(x * weights[:, None], y * weights, rcond=1e-10)
        if rank < x.shape[1]:
            raise ValueError("Unconstrained orbit shape")
        err = y - x @ beta
        scatter = 1.4826 * np.median(abs(err - np.median(err)))
        weights = np.sqrt(np.minimum(1, 1.5 * max(scatter, 1e-12) / np.maximum(abs(err), 1e-12)))
    return beta


def sample_flanks(d, q):
    # No overlap with any timing samples within 0.1 turn of this centre.
    keep = (abs(d) >= 0.11) & (abs(d) <= 0.39) & (abs(q - 0.5 * np.rint(2 * q)) > 0.065)
    for m in (keep & (d < 0), keep & (d > 0)):
        if m.sum() < 8 or np.ptp(d[m]) < 0.17 or (m & (abs(d) <= 0.23)).sum() < 3:
            return None
    return keep


def evaluate(o, method, t, flux, dt, roll, cross, clock, shape):
    q = (t - o.epoch_btjd) / o.inner_days
    y = flux / np.median(flux) - 1
    seconds = o.inner_days * DAY
    hours = o.inner_days * 24
    width = dt / o.inner_days
    template = integrate(shape.s.to_numpy(), shape.sym.to_numpy(), dt * DAY)
    rows = []
    curves = []
    # Tests at quarters have a 3.2% artificial dip at the optical prediction.
    for shift in (0, 0.25):
        for k, i, a in windows(o, t - shift * o.inner_days):
            turn = k + shift
            location = turn % 1
            d = q - turn
            keep = sample_flanks(d, q)
            if keep is None:
                continue
            if keep[i].any():
                raise ValueError("Slope and timing windows overlap")
            control = shift != 0
            delay = (design(o, [turn]) @ clock).item()
            injected = profile(a - delay / seconds, o.sigma_phase, width)
            counts = y[i] - 0.032 * injected if control else y[i]

            def time(values, phase=a, wd=width):
                centre, depth, err, _ = fit_window(phase, values, o.sigma_phase, wd)
                return centre * seconds, depth, err

            obs, depth, err = time(counts)

            def nearby(test, values=y, mask=keep, r=d):
                return np.median(values[mask & test & (abs(r) <= 0.23)])

            direct = 100 * (nearby(d > 0) - nearby(d < 0))
            peak = i[np.argmin(abs(a - delay / seconds))]
            md = dict(
                method=method,
                cycle=turn,
                phase=location,
                control=control,
                btjd=o.epoch_btjd + turn * o.inner_days,
                observed_s=obs,
                predicted_s=delay,
                error_s=obs - delay,
                depth_pct=100 * depth,
                rms_pct=100 * err,
                boundary=abs(obs / seconds) > 0.01999,
                roll=roll[peak],
                cross=cross[peak],
                sampling=(d[peak] - delay / seconds) / width,
                exposures=len(i),
                flanks=keep.sum(),
                min_phase_gap=np.min(abs(d[keep])) - np.max(abs(d[i])),
                flank_difference_pct=direct,
            )
            amp = 0.032 if location != 0.5 else 0.004
            for n in (2, 3, 4):
                h = harmonics(d[keep], n)
                beta = robust(h, y[keep])
                wave = harmonics(a, n) @ beta
                base = harmonics(GRID, n) @ beta
                angle = 2 * np.pi * delay / seconds * np.arange(1, n + 1)
                rate = 2 * np.pi * np.arange(1, n + 1) / hours
                slope = 100 * rate @ (-np.sin(angle) * beta[1 : n + 1] + np.cos(angle) * beta[n + 1 :])
                clean, adjusted, _ = time(counts - wave)
                fake, _, _ = time(wave - amp * injected)
                shaped, _, _ = time(wave - amp * template(a * seconds - delay))
                residual = y[keep] - h @ beta
                rows.append(
                    dict(
                        **md,
                        harmonics=n,
                        condition=np.linalg.cond(h),
                        slope_pct_hour=slope,
                        mean_pct=100 * beta[0],
                        swing_pct=100 * np.ptp(base),
                        at_eclipse_pct=100 * (beta[0] + beta[1 : n + 1].sum()),
                        flank_scatter_pct=100 * 1.4826 * np.median(abs(residual - np.median(residual))),
                        corrected_s=clean,
                        corrected_error_s=clean - delay,
                        corrected_depth_pct=100 * adjusted,
                        smooth_bias_s=fake - delay,
                        empirical_bias_s=shaped - delay,
                    )
                )
                if location == 0 and n == 3:
                    curves.append(
                        pd.DataFrame(
                            dict(
                                method=method,
                                cycle=turn,
                                phase=GRID,
                                level_pct=100 * base,
                                extrapolated=abs(GRID) < 0.11,
                            )
                        )
                    )
    return pd.DataFrame(rows), pd.concat(curves, ignore_index=True)


def association(x, y):
    if np.ptp(x) > 0 and np.ptp(y) > 0:
        return spearmanr(x, y).statistic
    return np.nan


def valid(t):
    return t[(~t.boundary) & (t.depth_pct > 0)].sort_values("cycle")


def fit_cv(t, columns, value="error_s", folds=6):
    """Fit the time-slope relation on other contiguous portions of the same campaign."""
    x = np.column_stack([np.ones(len(t)), *[t[k].to_numpy() for k in columns]])
    y = t[value].to_numpy()
    groups = np.array_split(np.arange(len(t)), min(folds, len(t) // 2))
    pred = np.empty_like(y)
    labels = np.zeros(len(y), dtype=int)
    for j, i in enumerate(groups):
        mask = np.ones(len(y), dtype=bool)
        mask[i] = False
        pred[i] = x[i] @ np.linalg.lstsq(x[mask], y[mask], rcond=1e-10)[0]
        labels[i] = j
    return pred, labels


def diagnostic(group, key):
    t = valid(group)
    if len(t) < 8:
        return None
    x = t.slope_pct_hour.to_numpy()
    y = t.error_s.to_numpy()
    w = t.smooth_bias_s.to_numpy()
    corrected = t.corrected_error_s.to_numpy()
    coeff = np.polyfit(x, y, 1)
    base, labels = fit_cv(t, [])
    pred, _ = fit_cv(t, ["slope_pct_hour"])
    improvement = (y - base) ** 2 - (y - pred) ** 2
    grid = np.array([association(np.roll(x, k), y) for k in range(len(x))])
    return dict(
        **key,
        total=len(group),
        n=len(t),
        min_gap=t.min_phase_gap.min(),
        slope_rank=grid[0],
        rank_shifts=sum(abs(grid) >= abs(grid[0]) - 1e-12),
        flanks_rank=association(t.flank_difference_pct, y),
        roll_rank=association(t.roll, y),
        sampling_rank=association(t.sampling, y),
        depth_rank=association(t.depth_pct, y),
        adjusted_rank=association(x, corrected),
        wave_rank=association(x, w),
        slope_coefficient=coeff[0],
        at_zero_s=coeff[1],
        error_median_s=np.median(y),
        scatter_s=np.std(y),
        adjusted_scatter_s=np.std(corrected),
        smooth_scatter_s=np.std(w),
        empirical_scatter_s=np.std(t.empirical_bias_s),
        smooth_median_s=np.median(w),
        smooth_max_s=np.max(abs(w)),
        baseline_cv_rms_s=rms(y - base),
        slope_cv_rms_s=rms(y - pred),
        better_events=sum(improvement > 0),
        blocks=max(labels) + 1,
        better_blocks=sum(np.bincount(labels, weights=improvement) > 0),
    )


def three(o, d, scale):
    out = []
    for n in [2, 3, 4]:
        sample = valid(d[(d.phase == 0) & (d.harmonics == n)])
        for method in ["sap", "roll"]:
            seasons = [sample[sample.method == m] for m in [method, "S45", "S72"]]
            seasons[1] = sample[sample.method.isin(["S45", "S46"])]
            for kind in ["observed_s", "corrected_s", "smooth_bias_s", "empirical_bias_s"]:
                cycles = np.array([g.cycle.median() for g in seasons])
                values = np.array([g[kind].median() for g in seasons])
                if kind.endswith("bias_s"):
                    values += np.array([g.predicted_s.median() for g in seasons])
                out.append(
                    dict(
                        method=method,
                        harmonics=n,
                        kind=kind,
                        n_k2=len(seasons[0]),
                        n_first=len(seasons[1]),
                        n_last=len(seasons[2]),
                        **compare_three(o, cycles, values, scale),
                    )
                )
    return pd.DataFrame(out)


def run(folder):
    o = targets().loc[TIC]
    clock = params(o)["pipeline"]
    shape = table("hi-k2-shape", RESULTS)
    parts = []
    waves = []
    for source in sources(o):
        method, t, flux, dt, roll, cross = source
        d, c = evaluate(o, method, t, flux, dt, roll, cross, clock, shape)
        print(source[0], len(d), "trials", flush=True)
        parts.append(d)
        waves.append(c)
    rows = pd.concat(parts, ignore_index=True)
    keys = ["method", "phase", "harmonics"]
    stats = []
    for key, part in rows.groupby(keys):
        r = diagnostic(part, dict(zip(keys, key, strict=True)))
        if r is not None:
            stats.append(r)
    report = pd.DataFrame(stats)
    for name, frame in [
        ("measurements", rows),
        ("profiles", pd.concat(waves, ignore_index=True)),
        ("fits", report),
        ("three", three(o, rows, clock[-1])),
    ]:
        write_csv(frame, folder / ("hi-wave-" + name + ".csv"))
    print(
        report.query("harmonics==3")[
            [
                "method",
                "phase",
                "n",
                "slope_rank",
                "slope_coefficient",
                "scatter_s",
                "smooth_scatter_s",
                "baseline_cv_rms_s",
                "slope_cv_rms_s",
            ]
        ]
        .round(2)
        .to_string(index=False)
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out", type=Path, default=RESULTS)
    run(p.parse_args().out)
