"""Is a shallow minimum displaced from the midpoint between the neighbouring deep minima?"""

import argparse
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.optimize import least_squares

from .core import DAY, DERIVED, PRIMARY, RESULTS, C, table, targets, write_csv
from .ground import predict_phases
from .inner_scale import models
from .orbit import design, orbit
from .predictions import fits
from .speed_tests import comparison
from .tess import fit_window, windows
from .timing import groups, trapezoid


def delay_seconds(period, k1, k2):
    return period * DAY * (k2 - k1) / (np.pi * C)


def midpoint(events):
    """A linear error in the ephemeris cancels. Both bracketing events must be present."""
    if events.duplicated(["sector", "cycle"]).any() or (events.cycle * 2 % 1).any():
        raise ValueError("Expected one event per integer or half-integer cycle and sector")
    d = events[~events.boundary].copy()
    z = d[["sector", "cycle", "offset_s"]].rename(columns={"offset_s": "centre_s"})
    for shift, label in [(0.5, "left_s"), (-0.5, "right_s")]:
        adjacent = d[["sector", "offset_s"]].assign(cycle=d.cycle + shift)
        z = z.merge(
            adjacent.rename(columns={"offset_s": label}),
            on=["sector", "cycle"],
            validate="one_to_one",
        )
    half = z.cycle % 1 == 0.5
    z["middle"] = np.where(half, "shallow", "deep")
    z["delta_s"] = (z.centre_s - 0.5 * (z.left_s + z.right_s)) * np.where(half, 1, -1)
    return z.sort_values(["sector", "cycle"])


def symmetric(phase, flux, width, dt, depth, degree):
    take = np.abs(phase) < 0.1
    x = phase[take]
    y = 100 * (flux[take] / np.median(flux) - 1)
    h = np.polynomial.polynomial.polyvander(x / 0.1, degree)

    def error(p):
        return y - h @ p[:-4] + p[-4] * trapezoid(x - p[-3], p[-2], p[-1], dt)

    start = np.r_[np.zeros(degree + 1), depth, 0.0, 0.004, 2.35 * width - 0.008]
    fit = least_squares(
        error,
        start,
        bounds=(
            [-50] * (degree + 1) + [0.01, -0.025, 0, 0.001],
            [50] * (degree + 1) + [25, 0.025, 0.05, 0.09],
        ),
        loss="soft_l1",
        f_scale=0.1,
        x_scale="jac",
    )
    if not fit.success:
        raise RuntimeError(fit.message)
    return fit.x[-3], fit.x[-4], fit.x[-2], fit.x[-1]


def curves(o, sector, arr, events, nominal, b):
    t, flux = arr[:, :2].T
    phase = predict_phases(o, t, events)[1]
    dt = np.median(np.diff(t)) / o.inner_days
    period_s = o.inner_days * DAY
    shapes = {}
    for degree in [2, 1, 3]:
        centers = []
        current = {}
        for k, depth in [(0, 3.0), (0.5, 0.5)]:
            u = phase - k - np.rint(phase - k)
            center, height, flat, edge = symmetric(u, flux, o.sigma_phase, dt, depth, degree)
            centers.append(center * period_s)
            current[k] = (height, flat, edge)
            if degree == 2:
                shapes[k] = current[k]
        yield (
            "pooled",
            dict(
                tic=o.name,
                sector=sector,
                degree=degree,
                deep_s=centers[0],
                shallow_s=centers[1],
                delta_s=centers[1] - centers[0],
                deep_pct=current[0][0],
                shallow_pct=current[0.5][0],
                deep_flat=current[0][1],
                shallow_flat=current[0.5][1],
                deep_edge=current[0][2],
                shallow_edge=current[0.5][2],
            ),
        )
    # Actual time samples, noiseless trapezoids from the quadratic fit. The flux zero
    # and scale cancel when the polynomial and eclipse depth are fitted together.
    sample = list(windows(o, t))
    times = design(o, np.array([e[0] for e in sample])) @ b
    for factor in (0, 1):
        for (cycle, _, x), center in zip(sample, times, strict=True):
            depth, flat, edge = shapes[cycle % 1]
            truth = center + (factor * nominal if cycle % 1 else 0.0)
            y = 1 - depth * 0.01 * trapezoid(x - truth / period_s, flat, edge, dt)
            shift = fit_window(x, y, o.sigma_phase, dt)[0]
            yield (
                f"synthetic_{factor}",
                dict(
                    tic=o.name,
                    sector=sector,
                    cycle=cycle,
                    offset_s=period_s * shift,
                    boundary=abs(shift) > 0.01999,
                ),
            )


def summary(o, label, kind, frame, expected):
    x = frame.delta_s.to_numpy()
    season = groups(o, frame.cycle.to_numpy())
    by_season = np.array([np.median(x[season == i]) for i in np.unique(season)])
    omitted = np.array([np.median(x[season != i]) for i in np.unique(season)])
    return dict(
        tic=o.name,
        series=label,
        middle=kind,
        n=len(frame),
        seasons=len(omitted),
        median_s=np.median(x),
        mean_s=np.mean(x),
        minimum_s=x.min(),
        maximum_s=x.max(),
        season_median_s=np.median(by_season),
        omit_min_s=omitted.min(),
        omit_max_s=omitted.max(),
        expected_s=expected,
        small_e_cos_omega=(np.median(x) - expected) * np.pi / (2 * o.inner_days * DAY),
    )


def run(folder):
    events = table("events", DERIVED)
    profile = models()
    profile["predicted_s"] = delay_seconds(profile.period, profile.K, profile.K2_kms)
    write_csv(
        profile[["tic", "selection", "omitted", "possible", "K", "K2_kms", "predicted_s"]],
        folder / "inner-lag-examples.csv",
    )
    wave = table("variation-retimed", RESULTS)
    pairs, sectors, totals, pooled = [], [], [], []
    with (
        np.load(DERIVED / "curves.npz", allow_pickle=False) as archive,
        np.load(DERIVED / "pipeline.npz", allow_pickle=False) as sp,
        np.load(DERIVED / "qlp.npz", allow_pickle=False) as qlp,
    ):
        for tic in PRIMARY:
            o = targets().loc[tic]
            p = profile[
                (profile.tic == tic) & (profile.selection == "all") & (profile.omitted == -1)
            ].iloc[0]
            expected = p.predicted_s
            full = events[events.tic == tic]
            s = full.sector.unique()
            index = full.groupby("sector").cycle.median()
            series = {"aperture": full}
            for source in ("sap", "pdcsap"):
                series[source] = comparison(o, s, source, sp, qlp)
            for mode, d in wave[wave.tic == tic].groupby("kind"):
                series["subtracted_" + mode] = d
            b = fits(o, events)[1]
            epochs = []
            for sector in s:
                arr = archive[f"t{tic}_s{sector}"]
                epochs.extend(curves(o, sector, arr, events, expected, b))
            for label in ("synthetic_0", "synthetic_1"):
                series[label] = pd.DataFrame([row for k, row in epochs if k == label])
            trap = pd.DataFrame([row for k, row in epochs if k == "pooled"])
            trap["cycle"] = trap.sector.map(index)
            pooled.append(trap)
            for degree, part in trap.groupby("degree"):
                totals.append(
                    summary(o, f"pooled_{degree}", "both", part.sort_values("cycle"), expected)
                )
            for label, sample in series.items():
                z = midpoint(sample)
                z["tic"], z["series"] = tic, label
                x = o.epoch_btjd + o.inner_days * z.cycle.to_numpy()
                path = orbit(o, np.concatenate([x - o.inner_days / 2, x, x + o.inner_days / 2]))[0]
                left, center, right = np.split(path, 3)
                z["wide_s"] = (
                    (center - 0.5 * (left + right)) * b[2] * np.where(z.middle == "shallow", 1, -1)
                )
                pairs.append(z)
                by = (
                    z.groupby(["sector", "middle"])
                    .agg(
                        cycle=("cycle", "median"),
                        n=("cycle", "size"),
                        delta_s=("delta_s", "median"),
                        wide_s=("wide_s", "median"),
                    )
                    .reset_index()
                )
                by["tic"], by["series"] = tic, label
                sectors.append(by)
                for kind, part in by.groupby("middle"):
                    totals.append(
                        summary(
                            o,
                            label,
                            kind,
                            part.sort_values("cycle"),
                            0.0 if label == "synthetic_0" else expected,
                        )
                    )
    r = pd.DataFrame(totals)
    print(r.round(4).to_string(index=False))
    for name, values in [("triplets", pairs), ("sectors", sectors), ("pooled", pooled)]:
        write_csv(pd.concat(values, ignore_index=True), folder / f"inner-lag-{name}.csv")
    write_csv(r, folder / "inner-lag.csv")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=RESULTS)
    run(parser.parse_args().out)
