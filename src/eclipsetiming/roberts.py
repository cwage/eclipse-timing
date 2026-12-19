"""Reconstruct Roberts (2026) on one star. Keep the input timestamps as the first test."""

import argparse
from pathlib import Path

import numpy as np
import pandas as pd
from astropy.time import Time

from .cohort_pixels import forecasts
from .core import BJD0, DAY, DERIVED, RESULTS, table, write_csv
from .orbit import kepler
from .qlp import TIC

J2017_5 = 2457936.875
LATE = (100, 101, 102, 103)
MODES = ("native", "late_only", "retimed", "drop_late", "retimed_det", "median_clock")


def published():
    rows = table("roberts-input", DERIVED).query("tic == @TIC").sort_values("tmid")
    if not rows.sector.is_unique or rows.initial_days.nunique() != 1:
        raise ValueError("Unexpected published sector table")
    return rows.reset_index(drop=True)


def light_curves(mode):
    if mode not in MODES:
        raise ValueError(mode)
    curves = {}
    with (
        np.load(DERIVED / "roberts-ffi.npz", allow_pickle=False) as sp,
        np.load(DERIVED / "qlp.npz", allow_pickle=False) as q,
    ):
        for r in published().itertuples():
            s = r.sector
            if s in LATE and mode == "drop_late":
                continue
            if s < 90:
                t, f, _ = sp[f"s{s}"].T
            else:
                data = q[f"t{TIC}_s{s}"]
                good = data[:, 5] == 1
                t = data[good, 3]
                if mode in ("retimed", "retimed_det") or (mode == "late_only" and s in LATE):
                    t = data[good, 4]
                if mode == "median_clock" and s in LATE:
                    t = t + np.median(data[good, 4] - t)
                f = data[good, 7 if mode == "retimed_det" else 6]
                use = np.isfinite(f) & np.isfinite(t)
                t, f = t[use], f[use]
            if mode != "retimed_det" and len(t) != r.n:
                raise ValueError(f"Sample changed in sector {s}")
            curves[s] = (t + BJD0, f / np.median(f))
    return curves


def folded_model(phase, flux, bins=200):
    """Periodically extend the piecewise linear interpolant past both boundaries."""
    index = np.floor(phase * bins).astype(int) % bins
    occupied = np.unique(index)
    centers = (occupied + 0.5) / bins
    med = np.array([np.median(flux[index == b]) for b in occupied])
    return np.concatenate([centers - 1, centers, centers + 1]), np.tile(med, 3)


def offset(phase, flux, model):
    # A sorted abscissa keeps the repeated interpolations fast.
    order = np.argsort(phase)
    p = phase[order]
    value = flux[order]

    def residual(shift):
        return value - np.interp(p - shift, *model)

    grid = np.linspace(-0.02, 0.02, 401)
    loss = np.array([np.sum(residual(s) ** 2) for s in grid])
    k = np.argmin(loss)
    if k == 0 or k == len(grid) - 1:
        raise ValueError("Shift is unconstrained at an edge of the grid")
    delta = loss[k - 1] + loss[k + 1] - 2 * loss[k]
    if delta <= 0:
        raise ValueError("Degenerate phase fit")
    step = grid[1] - grid[0]
    shift = grid[k] + 0.5 * step * (loss[k - 1] - loss[k + 1]) / delta
    return shift, step * np.sqrt(2 * np.var(residual(shift)) / delta)


def measure(curves, period, epoch):
    phases = {s: ((t - epoch) / period) % 1 for s, (t, f) in curves.items()}
    model = folded_model(
        np.concatenate(list(phases.values())), np.concatenate([f for t, f in curves.values()])
    )
    rows = []
    for sec, (t, f) in curves.items():
        if len(t) < 200:
            continue
        shift, sigma = offset(phases[sec], f, model)
        rows.append(dict(sector=sec, tmid=t.mean(), oc_d=shift * period, err_d=sigma * period, n=len(t)))
    return pd.DataFrame(rows)


def recover(mode):
    data = light_curves(mode)
    p = published().initial_days.iloc[0]
    origin = min(t.min() for t, f in data.values())
    for _ in range(3):
        frame = measure(data, p, origin)
        cycles = (frame.tmid - origin) / p
        slope, intercept = np.polyfit(cycles, frame.oc_d, deg=1, w=1 / frame.err_d)
        p += slope
        origin += intercept
    return measure(data, p, origin), origin, p


def shape(tcb, o):
    shift = np.arange(40)[:, None] / 40
    ep = o.t_periastron + J2017_5 + o.period * shift
    e = o.eccentricity
    w = np.radians(o.arg_periastron)
    ecc = kepler(2 * np.pi * (((tcb - ep) / o.period) % 1), e)
    return np.sin(w) * (np.cos(ecc) - e) + np.cos(w) * np.sqrt(1 - e**2) * np.sin(ecc)


def wls(x, y, err):
    a = x / err[:, None]
    coef = np.linalg.lstsq(a, y / err, rcond=None)[0]
    residual = (y - x @ coef) / err
    return coef, residual @ residual, np.linalg.inv(a.T @ a)


def leave_one(x, y, err):
    """Predict one omitted sector per fit, using an explicit refit, independent of PRESS algebra."""
    amps = []
    residual = []
    for i, row in enumerate(x):
        keep = np.arange(len(x)) != i
        b = wls(x[keep], y[keep], err[keep])[0]
        residual.append(y[i] - row @ b)
        amps.append(b[-1])
    return np.array(amps), np.array(residual)


def evaluate(rows, orbit=None, reference=None):
    o = forecasts().loc[TIC] if orbit is None else orbit
    ref = table("roberts-tested", DERIVED).set_index("tic").loc[TIC] if reference is None else reference
    t = Time(rows.tmid.to_numpy(), format="jd", scale="tdb").tcb.jd
    y = rows.oc_d.to_numpy() * DAY
    err = rows.err_d.to_numpy() * DAY
    base = np.column_stack([np.ones(len(t)), (t - t.mean()) / 365.25])
    paths = shape(t, o)
    design = np.column_stack([base, paths[0]])
    line, chi_line, _ = wls(base, y, err)
    full, chi_fixed, cov = wls(design, y, err)
    chis = np.array([wls(np.column_stack([base, path]), y, err)[1] for path in paths])
    best = (np.argmin(chis) / 40 + 0.5) % 1 - 0.5
    factor = max(1.0, chis.min() / (len(t) - 3))
    delta = (chi_line - chi_fixed) / factor
    coeff = full[-1]
    ratio = coeff / ref.reference_A_s
    _, pred_line = leave_one(base, y, err)
    amps, pred_full = leave_one(design, y, err)
    press = np.sum((pred_full / err) ** 2) / np.sum((pred_line / err) ** 2)
    same = bool(np.all(amps * coeff > 0))
    worst = np.max(abs(amps / coeff - 1))
    select = (
        len(t) >= 5
        and delta > 25
        and abs(best) <= 0.100000001
        and 0.3 <= abs(ratio) <= 2
        and (not ref.spectroscopic or ratio < 0)
    )
    stable = (
        select
        and len(t) >= 8
        and np.ptp(t) >= o.period
        and ref.clean
        and press <= 0.5
        and same
        and worst <= 0.5
    )
    stats = dict(
        nsec=len(t),
        selected=bool(select),
        timing_stability_subset=bool(stable),
        fixed_A_s=coeff,
        fixed_A_error_rescaled_s=np.sqrt(cov[-1, -1] * factor),
        reference_A_s=ref.reference_A_s,
        amplitude_ratio=ratio,
        scaled_delta_chi2=delta,
        variance_multiplier=factor,
        chi2_linear=chi_line,
        chi2_gaia_phase=chi_fixed,
        best_phase_offset=best,
        n_phases_delta_chi_le1=int(np.sum(chis - chis.min() <= factor)),
        loo_press_ratio=press,
        loo_sign_stable=same,
        loo_max_fractional_A_change=worst,
    )
    points = rows.assign(
        btjd=rows.tmid - BJD0,
        offset_s=y,
        error_s=err,
        delay_s=y - base @ full[:2],
        fit_s=paths[0] * coeff,
        linear_residual_s=y - base @ line,
        gaia_residual_s=y - design @ full,
        deleted_A_s=amps,
        deleted_linear_s=pred_line,
        deleted_gaia_s=pred_full,
    )
    return stats, points.drop(columns=["tic", "tmid", "oc_d", "err_d", "initial_days"], errors="ignore")


def check_original(stats, reference):
    for key, value in stats.items():
        if not np.isclose(value, reference[key], atol=1e-6, rtol=1.0e-8):
            raise ValueError(f"Published result not recovered for {key}: {value} vs {reference[key]}")


def analyze(folder):
    ref = table("roberts-tested", DERIVED).set_index("tic").loc[TIC]
    paper = published()
    summaries = []
    detail = []
    for mode in ("published",) + MODES:
        if mode == "published":
            observations, epoch, p = paper, np.nan, np.nan
        else:
            observations, epoch, p = recover(mode)
        stats, points = evaluate(observations)
        if mode in ("published", "native"):
            check_original(stats, ref)
        original = paper.set_index("sector").loc[observations.sector]
        diffs = (
            observations[["tmid", "oc_d", "err_d"]].to_numpy()
            - original[["tmid", "oc_d", "err_d"]].to_numpy()
        ) * DAY
        if mode == "native" and (np.max(abs(diffs[:, 0])) > 0.0001 or np.max(abs(diffs[:, 1:])) > 1e-6):
            raise ValueError("Sector timings differ from published values")
        points = points.assign(
            tic=TIC,
            mode=mode,
            diff_time_s=diffs[:, 0],
            diff_offset_s=diffs[:, 1],
            diff_err_s=diffs[:, 2],
        )
        detail.append(points)
        row = dict(tic=TIC, mode=mode, origin_btjd=epoch - BJD0, inner_days=p, **stats)
        summaries.append(row)
        print(
            mode,
            *(
                f"{k}={stats[k]:.5g}"
                for k in [
                    "fixed_A_s",
                    "scaled_delta_chi2",
                    "loo_press_ratio",
                    "loo_max_fractional_A_change",
                ]
            ),
            stats["selected"],
            stats["timing_stability_subset"],
            flush=True,
        )
    write_csv(pd.DataFrame(summaries), folder / "roberts-replay.csv")
    write_csv(pd.concat(detail, ignore_index=True), folder / "roberts-points.csv")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=RESULTS)
    analyze(parser.parse_args().out)
