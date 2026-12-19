"""How far must a single linear ephemeris miss TESS to reach the first four HI epochs?"""

import numpy as np
import pandas as pd

from .core import DAY, DERIVED, RESULTS, table, targets, write_csv
from .hi_fetch import TIC
from .hi_first import FIRST, series
from .orbit import design, solve, summaries
from .predictions import fits


def interval(n, lo, hi):
    """Feasible slopes from all pairs, allowing the intercept to float.

    Intercept intervals overlap exactly when every lower limit is below
    every upper limit. Use all ordered pairs to impose those inequalities.
    """
    x = np.asarray(n, dtype=float)
    dx = x[None, :] - x[:, None]
    dy = np.asarray(hi)[None, :] - np.asarray(lo)[:, None]
    if np.any((dx == 0) & (dy < 0)):
        return np.inf, -np.inf
    b = dy / np.where(dx == 0, 1, dx)
    return np.max(b[dx < 0], initial=-np.inf), np.min(b[dx > 0], initial=np.inf)


def minimum_tolerance(new, measured, old, old_low, old_high):
    """Find the smallest uniform slack per new visit consistent with all old ranges."""
    n = np.r_[new, old]

    def feasible(tol):
        return interval(n, np.r_[measured - tol, old_low], np.r_[measured + tol, old_high])

    left, right = 0.0, 3600.0
    lo, hi = feasible(right)
    if lo > hi:
        return np.nan, np.nan
    for _ in range(60):
        mid = (left + right) / 2
        lo, hi = feasible(mid)
        if lo <= hi:
            right = mid
        else:
            left = mid
    lo, hi = feasible(right)
    return right, (lo + hi) / 2


def earliest_span(new, times, eps, old):
    """Smallest and largest allowed prediction for a cycle before all the new data."""
    if np.max(old) >= np.min(new):
        raise ValueError("Prediction is inside the training interval")
    left, right = interval(new, times - eps, times + eps)
    if left > right:
        return np.nan, np.nan
    return (
        np.max(times - eps - right * new) + np.min(right * old),
        np.min(times + eps - left * new) + np.max(left * old),
    )


def limits():
    events = table("events", DERIVED)
    s = summaries(events, TIC)
    new = s.cycle.to_numpy()
    methods = table("sensitivity", DERIVED).query("tic==@TIC").set_index("sector").loc[s.index]
    methods["nominal_s"] = s.offset
    hist = table("hi-first", RESULTS).set_index("visit")
    bounds = []
    for method in ("flux", "aperture"):
        old = np.array([np.median(series(v, key=method).phases["reference"]) for v in FIRST])
        d = hist[hist.method == method].loc[list(FIRST)]
        for step in (1.0, 2.0):
            lo = 60 * (d.delay_min - step * (d.delay_min - d.lo_min)).to_numpy()
            hi = 60 * (d.delay_min + step * (d.hi_min - d.delay_min)).to_numpy()
            for name in ("nominal_s", "tight_s", "wide_s", "cubic_s"):
                y = methods[name].to_numpy()
                bound, shift = minimum_tolerance(new, y, old, lo, hi)
                a, b = earliest_span(new, y, 60, old)
                lo_p, hi_p = interval(new, y - 60, y + 60)
                bounds.append(
                    dict(
                        hi_method=method,
                        tess_method=name,
                        range_factor=step,
                        min_tess_tolerance_s=bound,
                        period_change_s=shift,
                        earliest_for_60s_min=a / 60,
                        latest_for_60s_min=b / 60,
                        min_period_change_for_60s=lo_p,
                        max_period_change_for_60s=hi_p,
                    )
                )
    return pd.DataFrame(bounds)


def params(o):
    events = table("events", DERIVED)
    visits = summaries(events, TIC)
    x = design(o, visits.cycle.to_numpy())
    constant, wide = fits(o, events)
    ds = table("hi-first", RESULTS).correction_s.iloc[0]
    models = dict(
        reference=np.zeros(3), linear=np.r_[constant, 0], wide=wide, shorter=np.array([0, ds, 0])
    )
    velocity = table("velocity-coefficients", RESULTS)
    for estimator in ("pipeline", "calcium"):
        r = velocity[
            (velocity.tic == TIC) & (velocity.estimator == estimator) & ~velocity.harmonic
        ].iloc[0]
        ab = solve(x[:, :2], visits.offset.to_numpy() - r.scale * x[:, 2])
        models[estimator] = np.r_[ab, r.scale]
    return models


def run():
    o = targets().loc[TIC]
    data = limits()
    write_csv(data, RESULTS / "hi-constant.csv")
    print(data.query("range_factor==1").round(3).to_string(index=False))
    rows = []
    s = summaries(table("events", DERIVED), TIC)
    x = design(o, s.cycle)
    for name, b in params(o).items():
        pred = x @ b
        for j, (sector, r) in enumerate(s.iterrows()):
            rows.append(
                dict(
                    model=name,
                    sector=sector,
                    cycle=r.cycle,
                    epoch_correction_s=b[0],
                    period_correction_s=b[1],
                    period_days=o.inner_days + b[1] / DAY,
                    scale=b[2],
                    predicted_s=pred[j],
                    observed_s=r.offset,
                    residual_s=r.offset - pred[j],
                )
            )
    write_csv(pd.DataFrame(rows), RESULTS / "hi-tess.csv")


if __name__ == "__main__":
    run()
