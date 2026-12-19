"""Screen for a sharp repeated eclipse without inspecting a wide orbit."""

import argparse
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.optimize import least_squares

from .core import DAY, DERIVED, RESULTS, table, write_csv
from .orbit import rms
from .tess import fit_window, profile

N_BINS = 256
RADIUS = 0.12


def centred(q):
    return q - np.rint(q)


def first_guess(ph, y, dt, min_bins=N_BINS // 2):
    """Circular matched filter on 256 phase medians with a local quadratic removed."""
    index = np.rint(ph * N_BINS).astype(int) % N_BINS
    folded = pd.Series(y).groupby(index).median()
    if len(folded) < min_bins:
        return None
    curve = np.interp(np.arange(N_BINS), folded.index, folded.values, period=N_BINS)
    k = int(RADIUS * N_BINS)
    u = np.arange(-k, k + 1) / N_BINS
    base = np.polynomial.polynomial.polyvander(u / RADIUS, 2)
    win = np.lib.stride_tricks.sliding_window_view(np.pad(curve, k, mode="wrap"), len(u))
    widths = np.array([0.012, 0.020, 0.030])
    waves = np.stack([-profile(u, w, dt) for w in widths], axis=1)
    cleaned = waves - base @ np.linalg.lstsq(base, waves, rcond=None)[0]
    norm = np.linalg.norm(cleaned, axis=0)
    projection = (win @ cleaned) / norm
    i, j = np.unravel_index(np.argmax(projection), projection.shape)
    return i / N_BINS, widths[j], projection[i, j] / norm[j]


def fit_curve(t, y, epoch, period, relaxed=False):
    ph = (t - epoch) / period
    dt = np.median(np.diff(t)) / period
    out = dict(points=len(t), mid_btjd=float(np.median(t)), cadence_s=dt * period * DAY)
    if not (dt > 0 and np.median(y) > 0 and len(y) > 100):
        return dict(**out, accepted=False, reason="bad sampling")
    y = 100 * (y / np.median(y) - 1)
    guess = first_guess(ph, y, dt, 48 if relaxed else N_BINS // 2)
    if guess is None:
        return dict(**out, accepted=False, reason="few phase bins")
    phase, width, depth = guess
    u = centred(ph - phase)
    take = abs(u) < RADIUS
    if sum(take) < 15:
        return dict(**out, accepted=False, reason="few points in window")
    u, f = u[take], y[take]
    base = np.polynomial.polynomial.polyvander(u / RADIUS, 2)

    def residual(p):
        return base @ p[:3] - p[3] * profile(u - p[4], p[5], dt) - f

    # Estimate local noise with successive samples. Retain outliers in the final scatter check.
    noise = np.clip(np.median(abs(np.diff(y))), 0.05, 1.0)
    sol = least_squares(
        residual,
        [np.median(f), 0.0, 0.0, np.clip(depth, 0, 100), 0.0, width],
        bounds=([-300, -300, -300, 0.0, -0.02, 0.003], [300, 300, 300, 150, 0.02, 0.055]),
        x_scale="jac",
        loss="soft_l1",
        f_scale=2 * noise,
        max_nfev=300,
    )
    depth, shift, width = sol.x[-3:]
    center = (phase + shift) % 1
    opposite = centred(ph - center - 0.5)
    second = abs(opposite) < RADIUS
    if sum(second) < 15:
        return dict(**out, accepted=False, reason="few points opposite")
    _, depth2, noise2, _ = fit_window(opposite[second], y[second], width, dt)
    d = rms(sol.fun)
    reason = "accepted"
    if not sol.success or abs(shift) >= 0.01999:
        reason = "unstable centre"
    elif not 1 <= depth <= 60:
        reason = "depth"
    elif not 0.006 <= width <= 0.04:
        reason = "width"
    elif d >= (1.0 if relaxed else 0.35) * depth:
        reason = "scatter"
    elif depth2 >= 0.8 * depth:
        reason = "similar depths"
    return dict(
        **out,
        accepted=reason == "accepted",
        reason=reason,
        rv_phase=center,
        depth_pct=depth,
        sigma=width,
        scatter_pct=d,
        opposite_pct=depth2,
        opposite_scatter_pct=noise2,
    )


def span(values):
    """Shortest arc containing all phases, returned along with an unwrapped representation."""
    p = np.asarray(values) % 1.0
    if not len(p):
        raise ValueError("No phases")
    ordered = np.sort(p)
    cut = np.argmax(np.diff(np.r_[ordered, ordered[0] + 1]))
    start = ordered[(cut + 1) % len(p)]
    unwrapped = p + (p < start)
    return float(np.ptp(unwrapped)), unwrapped


def classify(star, d):
    use = d[d.accepted].sort_values("mid_btjd")
    n = len(use)
    row = dict(
        tic=star.tic,
        source_id=star.source_id,
        eclipse_flag=star.eclipse_flag,
        sectors=len(d),
        kept=n,
        rv_days=star.rv_days,
        rv_power=star.rv_power,
    )
    if n == 0:
        return dict(**row, reason="no selected dips", timings=False, groups=0), None
    extent, angles = span(use.rv_phase.to_numpy())
    period = star.rv_days
    cycles = np.rint((use.mid_btjd.to_numpy() - star.rv_epoch) / period - angles)
    midtimes = star.rv_epoch + (cycles + angles) * period
    order = np.cumsum(np.diff(midtimes, prepend=midtimes[0]) > 85.0)
    groups = int(order.max() + 1)
    if n > 1:
        drift, zero = np.polyfit(cycles - cycles.mean(), angles, 1)
    else:
        zero = np.mean(angles)
        drift = np.nan
    distance = abs(zero - 0.5 * np.rint(zero * 2))
    reason = "accepted"
    if n < 0.75 * len(d):
        reason = "inconsistent dips"
    elif extent >= 0.20:
        reason = "ambiguous cycles"
    elif distance > 0.15:
        reason = "misaligned"
    elif groups < 4:
        reason = "few seasons"
    row.update(
        reason=reason,
        timings=reason == "accepted",
        groups=groups,
        depth_pct=use.depth_pct.median(),
        opposite_pct=use.opposite_pct.median(),
        phase_span=extent,
        rv_zero_distance=distance,
        linear_days=(1 + drift) * period,
    )
    assigned = use[["tic", "sector", "obsid"]].assign(
        cycle=cycles, rv_offset_s=angles * period * DAY, btjd=midtimes, group=order
    )
    return row, assigned


def run(folder, relaxed=False):
    stars = table("cohort-stars", RESULTS)
    idx = table("cohort-index", DERIVED)
    rows, summary, clocks = [], [], []
    with np.load(DERIVED / "cohort-light.npz", allow_pickle=False) as series:
        for star in stars[stars.accepted].itertuples():
            dips = []
            for entry in idx[idx.tic == star.tic].itertuples():
                t, f = series[f"o{entry.obsid}"].T
                detail = fit_curve(t, f, star.rv_epoch, star.rv_days, relaxed)
                dips.append(dict(tic=star.tic, sector=entry.sector, obsid=entry.obsid, **detail))
            rows.extend(dips)
            result, assignment = classify(star, pd.DataFrame(dips))
            summary.append(result)
            if assignment is not None:
                clocks.append(assignment)
    df = pd.DataFrame(summary)
    print(pd.crosstab(df.reason, df.eclipse_flag, margins=True))
    prefix = "cohort-relaxed" if relaxed else "cohort"
    write_csv(pd.DataFrame(rows), folder / f"{prefix}-dips.csv")
    write_csv(df, folder / f"{prefix}-selection.csv")
    write_csv(pd.concat(clocks, ignore_index=True), folder / f"{prefix}-epochs.csv")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out", type=Path, default=RESULTS)
    p.add_argument("--relaxed", action="store_true")
    args = p.parse_args()
    run(args.out, args.relaxed)
