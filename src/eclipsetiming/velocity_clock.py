"""Set the delay coefficient from Gaia velocity epochs alone, then test it on TESS."""

import argparse
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.optimize import minimize_scalar

from .core import AU, DAY, DERIVED, RESULTS, C, table, targets, write_csv
from .orbit import design, orbit, rms, solve, summaries
from .spectra import Spectra, ca_velocity, search
from .spectral_tests import blocks
from .survey_data import fields
from .survey_spectra import short_design
from .timing import groups, validate


def stars():
    first = targets()
    other = fields()
    return pd.concat([first, other.loc[~other.index.isin(first.index)]], verify_integrity=True)


def light_seconds(o):
    return o.semi_major_axis / o.parallax * np.sin(np.radians(o.inclination)) * AU / C


def single_fit(t, velocity, path, derivative, frequency, width, scale=0.0, harmonic=False):
    dt = t - t.mean() - scale * path / DAY

    def solution(d):
        phase = 2 * np.pi * dt * (frequency + d * width)
        x = np.column_stack([short_design(phase, harmonic), derivative])
        b = solve(x, velocity)
        return rms(velocity - x @ b), b

    grid = np.linspace(-1.0, 1.0, 21)
    cost = np.array([solution(d)[0] for d in grid])
    i = int(np.argmin(cost))
    opt = minimize_scalar(
        lambda q: solution(q)[0],
        bounds=(grid[max(0, i - 1)], grid[min(i + 1, len(grid) - 1)]),
        method="bounded",
        options={"xatol": 1.0e-8},
    )
    if not opt.success:
        raise ValueError("Local period fit failed")
    d = grid[i] if cost[i] <= opt.fun else opt.x
    residual, b = solution(d)
    return dict(
        scale=b[-1],
        inner_fit_days=1 / (frequency + d * width),
        edge=abs(d) > 0.99999,
        inner_K_kms=np.hypot(*b[1:3]),
        residual_kms=residual,
    )


def iteration(t, velocity, path, derivative, frequency, width, harmonic=False):
    initial = single_fit(t, velocity, path, derivative, frequency, width, harmonic=harmonic)
    fit = initial
    for _i in range(20):
        old = fit["scale"]
        fit = single_fit(t, velocity, path, derivative, frequency, width, old, harmonic)
        if abs(fit["scale"] - old) < 1.0e-6:
            break
    return fit | dict(
        initial_scale=initial["scale"], iterations=_i + 1, converged=abs(fit["scale"] - old) < 1.0e-6
    )


def speed(o):
    """No TESS ephemeris, period, flux, or timing observation enters this fit."""
    spec = Spectra.load(o.name)
    t = spec.t
    path, derivative = orbit(o, t)
    labels = blocks(t)
    width = 0.5 / np.ptp(t)
    for name, y in [("pipeline", spec.v), ("calcium", ca_velocity(spec.flux))]:
        period, power = search(t, y)
        for harmonic in (False, True):
            full = iteration(t, y, path, derivative, 1 / period, width, harmonic)
            deleted = []
            for k in np.unique(labels):
                use = labels != k
                deleted.append(
                    iteration(t[use], y[use], path[use], derivative[use], 1 / period, width, harmonic)
                )
            a = np.array([v["scale"] for v in deleted])
            scale = full["scale"]
            yield dict(
                tic=o.name,
                estimator=name,
                harmonic=harmonic,
                n=len(t),
                span_days=np.ptp(t),
                period_search_days=period,
                power=power,
                **full,
                gaia_seconds=light_seconds(o),
                predicted_seconds=light_seconds(o) * scale,
                blocks=len(deleted),
                min_scale=a.min(),
                max_scale=a.max(),
                same_sign=bool(np.all(a * scale > 0)),
                omitted_converged=all(v["converged"] for v in deleted),
                omitted_edges=sum(v["edge"] for v in deleted),
            )


def score(o, events, scale, source, secondary=False):
    s = summaries(events, o.name, secondary)
    row = dict(
        tic=o.name,
        source=source,
        kind="shallow" if secondary else "deep",
        sectors=len(s),
        events=s.n.sum(),
        seasons=0,
        scale=scale,
        boundary=int(
            events.loc[(events.tic == o.name) & ((events.cycle % 1 != 0) == secondary), "boundary"].sum()
        ),
    )
    if len(s) == 0:
        return row, None
    cycle = s.cycle.to_numpy()
    g = groups(o, cycle)
    row["seasons"] = len(np.unique(g))
    if row["seasons"] < 4:
        return row, None
    obs = s.offset.to_numpy()
    x = design(o, cycle)
    linear = validate(x[:, :2], obs, g)
    fixed = validate(x[:, :2], obs - scale * x[:, 2], g)
    free = validate(x, obs, g)
    row.update(
        free_scale=solve(x, obs)[-1],
        linear_rms_s=rms(linear),
        gaia_rms_s=rms(fixed),
        fit_rms_s=rms(free),
        improved=sum(abs(fixed) < abs(linear)),
        improved_seasons=sum(rms(fixed[g == k]) < rms(linear[g == k]) for k in np.unique(g)),
    )
    detail = s.reset_index().assign(
        tic=o.name,
        kind=row["kind"],
        source=source,
        season=g,
        predicted_s=scale * x[:, 2],
        linear_error_s=linear,
        gaia_error_s=fixed,
        fit_error_s=free,
    )
    return row, detail


def analyze(folder):
    objects = stars()
    data = pd.DataFrame([r for _, o in objects.iterrows() for r in speed(o)])
    data["photometric_days"] = data.tic.map(objects.inner_days)
    data["frequency_gap_bins"] = (
        abs(1 / data.inner_fit_days - 1 / data.photometric_days) * data.span_days
    )
    core = data[(data.estimator == "pipeline") & ~data.harmonic].set_index("tic")
    write_csv(data, folder / "velocity-coefficients.csv")
    print(
        core[
            ["period_search_days", "frequency_gap_bins", "scale", "min_scale", "max_scale", "converged"]
        ].round(4)
    )
    curves = pd.concat(
        [
            table("events", DERIVED),
            table("cohort-events", DERIVED).query("tic != 289095474"),
            table("extra-events", DERIVED),
        ],
        ignore_index=True,
    )
    if curves.duplicated(["tic", "sector", "cycle"]).any():
        raise ValueError("Duplicate eclipse")
    summary, detail = [], []
    for tic, o in objects.iterrows():
        for secondary in (False, True):
            row, obs = score(o, curves, core.loc[tic, "scale"], "pixels", secondary)
            summary.append(row)
            if obs is not None:
                detail.append(obs)
    scores = pd.DataFrame(summary)
    write_csv(scores, folder / "velocity-timing.csv")
    write_csv(pd.concat(detail, ignore_index=True), folder / "velocity-sectors.csv")
    print(
        scores[
            [
                "tic",
                "kind",
                "sectors",
                "seasons",
                "scale",
                "free_scale",
                "linear_rms_s",
                "gaia_rms_s",
                "improved",
            ]
        ]
        .round(2)
        .to_string(index=False)
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out", type=Path, default=RESULTS)
    analyze(p.parse_args().out)
