"""Forecast only. A separate, signed velocity-based test for TIC 364112579 in S114."""

import argparse
from pathlib import Path

import numpy as np
import pandas as pd
import tess_stars2px as tesspoint
from astropy.time import Time

from .core import BJD0, DAY, DERIVED, RESULTS, table, write_csv
from .orbit import design, solve, summaries
from .roberts import TIC
from .timing import groups
from .uncertainty import SCHEDULE, earth_time
from .velocity_clock import stars

SECTOR = 114
BASENAME = "predictions-364112579"


def geometry(o):
    info = tesspoint.tess_stars2px_function_entry(np.array([TIC]), np.array([o.ra]), np.array([o.dec]))
    df = pd.DataFrame(
        dict(
            zip(
                ["tic", "ecl_lon", "ecl_lat", "sector", "camera", "ccd", "column", "row"],
                info[:8],
                strict=True,
            )
        )
    )
    visits = table("cohort-visits", DERIVED)
    old = visits[(visits.tic == TIC) & (visits.kept > 0)]
    cols = ["sector", "camera", "ccd"]
    if set(df[df.sector <= 111][cols].itertuples(index=False, name=None)) != set(
        old[cols].itertuples(index=False, name=None)
    ):
        raise ValueError("Historical sectors do not agree")
    planned = df[df.sector.between(112, 125)]
    if planned.sector.tolist() != [SECTOR]:
        raise ValueError("Plan changed")
    return planned.assign(start=SCHEDULE[SECTOR][0], stop=SCHEDULE[SECTOR][1])


def three_clocks(x, y, future, a):
    lin = solve(x[:, :2], y)
    timed = solve(x[:, :2], y - a * x[:, 2])
    return np.column_stack([future[:, :2] @ lin, future @ np.r_[timed, a], future @ solve(x, y)])


def calculate(o, frame, a, secondary):
    tic = o.name
    s = summaries(frame, tic, secondary)
    g = groups(o, s.cycle.to_numpy())
    if len(s) != 10 or len(np.unique(g)) != 5:
        raise ValueError("Unexpected training sectors")
    t0, t1 = Time(["2026-12-30", "2028-01-03"], scale="tdb").jd - BJD0
    n = np.arange(
        np.floor((t0 - o.epoch_btjd) / o.inner_days), np.ceil((t1 - o.epoch_btjd) / o.inner_days)
    )
    if secondary:
        n += 0.5
    observed = s.offset.to_numpy()
    x = design(o, s.cycle)
    future = design(o, n)
    b = three_clocks(x, observed, future, a)
    folds = np.stack([three_clocks(x[g != k], observed[g != k], future, a) for k in np.unique(g)])
    base = o.epoch_btjd + n * o.inner_days
    mask = earth_time(o, base + b[:, 1] / DAY)
    result = pd.DataFrame(
        dict(
            tic=tic,
            kind="shallow" if secondary else "deep",
            cycle=n,
            est_utc=mask,
            btjd_reference=base,
            btjd_constant=base + b[:, 0] / DAY,
            btjd_velocity=base + b[:, 1] / DAY,
            btjd_fit=base + b[:, 2] / DAY,
            velocity_scale=a,
            shift_s=b[:, 1] - b[:, 0],
            free_shift_s=b[:, 2] - b[:, 0],
            min_omit_shift_s=(folds[:, :, 1] - folds[:, :, 0]).min(axis=0),
            max_omit_shift_s=(folds[:, :, 1] - folds[:, :, 0]).max(axis=0),
            omit_velocity_span_s=np.ptp(folds[:, :, 1], axis=0),
        )
    )
    day = result.est_utc.str[:10]
    result["planned_sector"] = np.where(
        (day >= SCHEDULE[SECTOR][0]) & (day < SCHEDULE[SECTOR][1]), SECTOR, 0
    )
    return result[day.str[:4] == "2027"]


def analyze(folder):
    o = stars().loc[TIC]
    plan = geometry(o)
    data = table("cohort-events", DERIVED)
    velocity = table("velocity-coefficients", folder)
    a = velocity.loc[
        (velocity.tic == TIC) & (velocity.estimator == "pipeline") & ~velocity.harmonic, "scale"
    ].item()
    result = pd.concat([calculate(o, data, a, k) for k in [False, True]], ignore_index=True).sort_values(
        "cycle"
    )
    write_csv(plan, folder / "pointing-364112579.csv")
    write_csv(result, folder / (BASENAME + ".csv"))
    print(plan.to_string(index=False))
    sample = result[result.planned_sector == SECTOR]
    print(sample.groupby("kind").shift_s.agg(["count", "min", "median", "max"]))
    print(
        sample.groupby("kind")[
            ["free_shift_s", "min_omit_shift_s", "max_omit_shift_s", "omit_velocity_span_s"]
        ]
        .median()
        .to_string()
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=RESULTS)
    analyze(parser.parse_args().out)
