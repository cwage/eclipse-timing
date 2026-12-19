"""Triage the velocity-selected sample using only the short clocks and the light curves."""

import argparse
from pathlib import Path

import numpy as np
import pandas as pd

from .cohort_fetch import crosswalk, select
from .core import DERIVED, RESULTS, table, write_csv
from .orbit import solve
from .spectra import search

RATIOS = np.array([0.5, 1.0, 2.0])


def identify():
    d = select(table("cohort-catalogue", DERIVED))
    cross = crosswalk()
    missing = table("cohort-unmatched", DERIVED)
    pairs = cross[["source_id", "TICID"]].drop_duplicates().rename(columns={"TICID": "tic"})
    labelled = pd.concat([pairs, missing[["source_id", "tic"]]], ignore_index=True)
    labelled["tic"] = labelled.tic.astype(int)
    if set(labelled.source_id) != set(d.source_id) or labelled.tic.duplicated().any():
        raise ValueError("Inconsistent target list")
    stars = d.merge(labelled, on="source_id", validate="m:1")
    count = table("cohort-index", DERIVED).groupby("tic").size()
    stars["sectors"] = stars.tic.map(count).fillna(0).astype(int)
    return stars


def rotation(t, y, period):
    """Epoch of descending systemic velocity crossing, near the middle of the RVS run."""
    t0 = t.mean()
    theta = 2 * np.pi * (t - t0) / period
    gamma, s, c = solve(np.column_stack([np.ones_like(t), np.sin(theta), np.cos(theta)]), y)
    phase = np.arctan2(c, -s) / (2 * np.pi)
    return t0 + phase * period, gamma, np.hypot(s, c)


def radial(tic, sample, v):
    o = sample.iloc[0]
    periods = np.sort(sample.rotation_period_days.unique())
    row = dict(
        tic=int(tic),
        source_id=o.source_id,
        eclipse_flag=o.eclipse_flag,
        sectors=o.sectors,
        rv_n=len(v),
        periods=len(periods),
        catalogue_period=periods[0],
        second_period=periods[-1] if len(periods) > 1 else np.nan,
    )
    if len(v) < 12:
        return dict(**row, accepted=False, reason="few velocities")
    t, y = v.btjd.to_numpy(), v.radial_velocity.to_numpy()
    period, power = search(t, y)
    zero, gamma, km_s = rotation(t, y, period)
    e = abs(period / (periods[:, None] * RATIOS) - 1)
    i, j = np.unravel_index(e.argmin(), e.shape)
    reason = "accepted"
    if o.sectors == 0:
        reason = "no TARS sectors"
    elif power < 0.60:
        reason = "low RV power"
    elif e[i, j] > 0.02:
        reason = "period mismatch"
    return dict(
        **row,
        rv_days=period,
        rv_power=power,
        rv_epoch=zero,
        v0_kms=gamma,
        K_kms=km_s,
        near_catalogue=periods[i],
        factor=RATIOS[j],
        fractional_error=e[i, j],
        accepted=reason == "accepted",
        reason=reason,
    )


def run(folder):
    rv = table("cohort-rvs", DERIVED)
    rows = []
    for tic, sample in identify().groupby("tic"):
        v = rv[rv.source_id == sample.source_id.iloc[0]]
        rows.append(radial(tic, sample, v))
    d = pd.DataFrame(rows)
    print(pd.crosstab(d.reason, d.eclipse_flag, margins=True).to_string())
    write_csv(d, folder / "cohort-stars.csv")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out", type=Path, default=RESULTS)
    run(p.parse_args().out)
