"""Explore quadratic eclipse schedules anchored at opposite ends of the historical record."""

import argparse
from dataclasses import dataclass
from pathlib import Path

import numpy as np
import pandas as pd

from .core import DAY, DERIVED, RESULTS, table, targets, write_csv
from .hi_batch import windows
from .hi_clock import SCIENCE
from .hi_compare import score
from .hi_constant import params
from .hi_fetch import TIC
from .hi_first import FIRST, series
from .orbit import design, orbit, rms, solve, summaries


@dataclass
class Schedule:
    a: float
    b: float
    c: float
    k: float

    def delay(self, n, z):
        return self.a + self.b * n + self.c * n**2 + self.k * z

    def advance(self, o, t):
        n = (t - o.epoch_btjd) / o.inner_days
        z, _ = orbit(o, t)
        return n - self.delay(n, z) / (DAY * o.inner_days)


def anchor(o, old, k=0.0):
    """The apparent delay from a free sine and cosine on the old velocity dates."""
    t = old.btjd.to_numpy()
    _, v = orbit(o, t)
    n = (t - o.epoch_btjd) / o.inner_days
    w = 2 * np.pi * n
    x = np.column_stack([np.ones(len(n)), -np.sin(w), np.cos(w)])
    b = solve(x, old.rv_kms.to_numpy() - k * v)
    return np.median(n), np.arctan2(b[2], b[1]) / (2 * np.pi)


def through(o, tess, old, turn=0, k=0.0):
    """Eliminate curvature by imposing one historical offset, then least squares for TESS."""
    n0, phase = anchor(o, old, k)
    z0 = design(o, [n0])[0, 2]
    target = (phase + turn) * o.inner_days * DAY - k * z0
    n = tess.cycle.to_numpy()
    z = design(o, n)[:, 2]
    frac = (n / n0) ** 2
    x = np.column_stack([1 - frac, n - n0 * frac])
    a, b = solve(x, tess.offset.to_numpy() - k * z - frac * target)
    return Schedule(a, b, (target - a - b * n0) / n0**2, k)


def reverse(o, tess, early, k=0.0, floor=30.0):
    """Use the first four HI estimates and TESS. The old velocities play no role."""
    n = np.r_[tess.cycle, early.cycle]
    z = design(o, n)[:, 2]
    error = np.r_[np.full(len(tess), floor), 30 * (early.hi_min - early.lo_min)]
    y = np.r_[tess.offset, early.delay_min * 60]
    x = np.column_stack([np.ones(len(n)), n, n**2])
    a, b, c = solve(x / error[:, None], (y - k * z) / error)
    return Schedule(a, b, c, k)


def transfer(clock, o, old):
    """Amplitudes use the Gaia points only. Return predictions on all old dates."""
    vel = table("spectra")
    vel = vel[(vel.tic == TIC) & (vel.measurement == "gaia")]
    t = np.r_[vel.btjd, old.btjd]
    train = np.arange(len(t)) < len(vel)
    _, v = orbit(o, t)
    q = clock.advance(o, t)
    x = np.column_stack([np.ones(len(t)), -np.sin(2 * np.pi * q)])
    b = solve(x[train], vel.km_s.to_numpy() - clock.k * v[train])
    model = x @ b + clock.k * v
    truth = old.rv_kms.to_numpy()
    ratio = solve(x[~train], truth - clock.k * v[~train])
    return dict(
        gaia_gamma=b[0],
        gaia_amplitude=b[1],
        gaia_rms=rms(model[train] - vel.km_s.to_numpy()),
        old_rms=rms(model[~train] - truth),
        old_free_rms=rms(x[~train] @ ratio + clock.k * v[~train] - truth),
    ), model[~train]


def epochs(method):
    out = table("hi-first", RESULTS)
    data = out[(out.visit.isin(FIRST)) & (out.method == method)].copy()
    data["cycle"] = [np.median(series(v, key=method).phases["reference"]) for v in data.visit]
    return data


def models(o):
    tess = summaries(table("events", DERIVED), TIC)
    old = table("fleming-epochs", RESULTS)
    orig = params(o)
    clocks = {key: Schedule(p[0], p[1], 0, p[2]) for key, p in orig.items()}
    for name, turn in [("quadratic", 0), ("minus", -1), ("plus", 1)]:
        clocks[name] = through(o, tess, old, turn=turn)
    for name in ("pipeline", "calcium"):
        clocks["quadratic_" + name] = through(o, tess, old, k=orig[name][2])
    for method in ("flux", "aperture"):
        early = epochs(method)
        clocks["reverse_" + method] = reverse(o, tess, early)
        clocks["reverse_" + method + "_pipeline"] = reverse(o, tess, early, k=orig["pipeline"][2])
    return clocks


def parameters(o, clocks):
    tess = summaries(table("events", DERIVED), TIC)
    old = table("fleming-epochs", RESULTS)
    n0, d0 = anchor(o, old)
    x = design(o, tess.cycle)
    columns = []
    checks = old[["hjd", "btjd", "rv_kms", "rv_error_kms"]].copy()
    for name, clock in clocks.items():
        error = clock.delay(x[:, 1], x[:, 2]) - tess.offset.to_numpy()
        prediction = clock.delay(n0, design(o, [n0])[0, 2]) / (DAY * o.inner_days)
        stats, checks[name] = transfer(clock, o, old)
        columns.append(
            dict(
                model=name,
                epoch_s=clock.a,
                period_s=clock.b,
                quadratic_s=clock.c,
                scale=clock.k,
                apparent_s_per_year=2 * clock.c * 365.25 / o.inner_days,
                old_ref_cycles=d0,
                old_model_cycles=prediction,
                tess_rms_s=rms(error),
                **stats,
            )
        )
    return pd.DataFrame(columns), checks


def sensitivity(o):
    tess = summaries(table("events", DERIVED), TIC)
    old = table("fleming-epochs", RESULTS)
    night = np.floor(old.btjd.to_numpy())
    rows = []
    for when in [None, *np.unique(night)]:
        obs = old if when is None else old[night != when]
        n, p = anchor(o, obs)
        c = through(o, tess, obs)
        out = dict(
            kind="omit_night", omitted=when, n=n, old_delay_cycles=p, period_s=c.b, quadratic_s=c.c
        )
        for v in FIRST:
            x = np.median(series(v).phases["reference"])
            out[v] = c.delay(x, 0) / 60
        rows.append(out)
    for method in ("flux", "aperture"):
        points = epochs(method)
        for floor in (10.0, 30.0, 60.0):
            for when in [None, *FIRST]:
                reduced = points if when is None else points[points.visit != when]
                c = reverse(o, tess, reduced, floor=floor)
                n, p = anchor(o, old)
                rows.append(
                    dict(
                        kind="reverse_" + method,
                        omitted=when,
                        n=n,
                        floor_s=floor,
                        old_delay_cycles=c.delay(n, 0) / (DAY * o.inner_days),
                        period_s=c.b,
                        quadratic_s=c.c,
                    )
                )
    return pd.DataFrame(rows)


def evaluate(o, clocks, selection):
    rows = []
    for rec in windows(selection):
        for method in ("flux", "aperture"):
            try:
                c = series(rec.visit, SCIENCE, key=method)
            except ValueError as e:
                if str(e).startswith("Too few exposures"):
                    continue
                raise
            phase = c.phases["reference"]
            z = design(o, phase)[:, 2]
            for key, clock in clocks.items():
                delta = clock.delay(phase, z)
                trace = c.evaluate(phase - delta / (DAY * o.inner_days), [0])[:, 0]
                rows.append(
                    dict(
                        model=key,
                        visit=rec.visit,
                        method=method,
                        role=rec.role,
                        side=rec.side,
                        frames=len(phase),
                        delay_min=np.median(delta) / 60,
                        **score(*trace),
                    )
                )
    return pd.DataFrame(rows)


def group_stats(study):
    rows = []
    sets = {
        "through_2018": study.visit.isin(
            [*FIRST, "A11", "A12", "A13", "A14", "A16", "A17", "A18a", "A18b"]
        ),
        "B": study.side == "b",
        "A19_on": (study.side == "a")
        & (~study.visit.isin([*FIRST, "A11", "A12", "A13", "A14", "A16", "A17", "A18a", "A18b"])),
        "all": np.ones(len(study), dtype=bool),
    }
    for label, condition in sets.items():
        for (method, model), d in study[condition].groupby(["method", "model"]):
            rows.append(
                dict(
                    sample=label,
                    method=method,
                    model=model,
                    visits=len(d),
                    frames=d.frames.sum(),
                    **score(d.num.sum(), d.den.sum()),
                )
            )
    return pd.DataFrame(rows)


def run(folder, selection):
    o = targets().loc[TIC]
    clocks = models(o)
    par, vel = parameters(o, clocks)
    sens = sensitivity(o)
    data = evaluate(o, clocks, selection)
    summary = group_stats(data)
    for name, df in [
        ("clocks", par),
        ("velocities", vel),
        ("sensitivity", sens),
        ("visits", data),
        ("test", summary),
    ]:
        write_csv(df, folder / f"hi-history-{name}.csv")
    print(
        par[["model", "period_s", "apparent_s_per_year", "old_model_cycles", "tess_rms_s", "old_rms"]]
        .round(4)
        .to_string(index=False)
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("visits", nargs="*")
    p.add_argument("--out", type=Path, default=RESULTS)
    args = p.parse_args()
    if args.visits and args.out.resolve() == RESULTS:
        p.error("A subset requires a new location")
    run(args.out, args.visits)
