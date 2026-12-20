"""Repeat the sine search on individual eclipses and on one point per TESS sector."""

import argparse
from pathlib import Path

import numpy as np
import pandas as pd

from .core import DERIVED, PRIMARY, RESULTS, table, write_csv
from .free_period import fit, sample, search, wave, weights


def sector_medians(d):
    """Take the median date and the median timing offset separately."""
    return d.groupby("sector", as_index=False)[["t", "y"]].median()


def fit_period(d, period):
    return fit(wave(d.t.to_numpy(), 1 / period), d.y.to_numpy(), weights(d))


def compare(d):
    medians = sector_medians(d)
    events, _ = search(d)
    reduced, _ = search(medians)
    best, second = reduced[:2]
    period = best["period_d"]

    # Score the unchanged median fit and a refit at that same period on all
    # retained eclipses. Both use the primary search's equal weight per sector.
    beta, _ = fit_period(medians, period)
    residual = d.y.to_numpy() - wave(d.t.to_numpy(), 1 / period) @ beta
    _, refit_rms = fit_period(d, period)
    return dict(
        events=len(d),
        sectors=len(medians),
        event_period_d=events[0]["period_d"],
        event_rms_s=events[0]["rms_s"],
        median_period_d=period,
        median_rms_s=best["rms_s"],
        runner_up_d=second["period_d"],
        runner_up_rms_s=second["rms_s"],
        median_on_events_s=np.sqrt(weights(d) @ residual**2),
        refit_rms_s=refit_rms,
    )


def run(out):
    events = table("events", DERIVED)
    rows = []
    for tic in PRIMARY:
        d = sample(events, tic)
        # Define the seasons once on the original dates, before any aggregation.
        for omit in [-1, *d.season.unique()]:
            rows.append(dict(tic=tic, omit=omit, **compare(d[d.season != omit])))
    results = pd.DataFrame(rows)
    write_csv(results, out / "free-period-medians.csv")
    print("Sine periods in days. Omit -1 keeps all seasons. Season 0 is the first.")
    cols = ["tic", "omit", "events", "sectors", "event_period_d", "median_period_d"]
    print(results[cols].round(2).to_string(index=False))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=RESULTS)
    run(parser.parse_args().out)
