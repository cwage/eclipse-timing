"""Compare frozen TESS-only fits to Gaia and future windows. Never used in the period search."""

import argparse
from pathlib import Path

import numpy as np
import pandas as pd

from .core import DAY, DERIVED, PRIMARY, RESULTS, table, targets, write_csv
from .free_kepler import ellipse
from .free_period import PIVOT, fit, sample
from .orbit import orbit


def candidates(folder, tic):
    a = table("free-period-peaks", folder)
    b = table("free-period-ellipses", folder)
    sine = a[(a.tic == tic) & (a["sample"] == "deep")].assign(ecc=0.0, phase_rad=0.0)
    elliptical = b[(b.tic == tic) & (b.omit == -1)]
    for kind, records in (("sine", sine), ("ellipse", elliptical)):
        best = records.iloc[0]
        other = records[abs(records.period_d / best.period_d - 1) > 0.10].iloc[0]
        yield kind, best
        yield kind + "-other", other


def components(p, t):
    x = ellipse(t, 1 / p.period_d, p.ecc, p.phase_rad)
    return x[:, :2] @ [p.intercept_s, p.trend_s_per_kd], x[:, 2:] @ [p.cos_s, p.sin_s]


def agreement(star, p, t):
    # Only a constant offset and one signed multiplier. No change of phase or period.
    z = orbit(star, t + PIVOT)[0]
    _, signal = components(p, t)
    (off, scale), rms = fit(np.column_stack((np.ones_like(t), z)), signal, np.ones(len(z)) / len(z))
    return dict(
        zero_s=off,
        scale=scale,
        rms_s=rms,
        corr=np.corrcoef(z, signal)[0, 1],
        peak_diff_s=np.max(np.abs(signal - off - scale * z)),
    )


def run(out):
    # Read previously saved planned cycle dates. Leave their original predictions intact.
    future = table("predictions-2027", RESULTS)
    events = table("events", DERIVED)
    scores, plans = [], []
    for tic in PRIMARY:
        star = targets().loc[tic]
        d = sample(events, tic)
        times = d.t.to_numpy()
        span = np.linspace(times.min(), times.max(), 2501)
        window = future[(future.tic == tic) & (future.planned_sector > 0)].copy()
        plan = window[["tic", "cycle", "planned_sector", "btjd_constant", "shift_s"]].rename(
            columns={"shift_s": "original_orbit_s"}
        )
        nominal = window.btjd_reference.to_numpy()
        for kind, p in candidates(out, tic):
            for name, t in (("sampled", times), ("uniform", span)):
                scores.append(
                    dict(
                        tic=tic,
                        kind=kind,
                        grid=name,
                        period_d=p.period_d,
                        ecc=p.ecc,
                        gaia_d=star.period,
                        gaia_e=star.eccentricity,
                        **agreement(star, p, t),
                    )
                )
            trend, signal = components(p, nominal - PIVOT)
            plan[kind.replace("-", "_") + "_s"] = (
                (nominal - window.btjd_constant.to_numpy()) * DAY + trend + signal
            )
        plans.append(plan)
    summary = pd.DataFrame(scores)
    forecast = pd.concat(plans, ignore_index=True)
    write_csv(summary, out / "free-period-comparison.csv")
    write_csv(forecast, out / "free-period-future.csv")
    print(summary.loc[summary.grid == "uniform"].round(4).to_string(index=False))
    print(forecast.groupby(["tic", "planned_sector"]).median().round(2).to_string())


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=RESULTS)
    run(parser.parse_args().out)
