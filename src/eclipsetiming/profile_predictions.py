"""Supplementary 2027 predictions. Keep the original timing test separate."""

import argparse
from pathlib import Path

import numpy as np
import pandas as pd

from .core import DAY, DERIVED, RESULTS, table, targets, write_csv
from .orbit import design, summaries
from .profile_archives import fixed_clock
from .profile_timing import locked

BASENAME = "predictions-profiles"


def predictions(folder):
    d = table("predictions-2027", folder)
    fits, _ = locked(folder)
    fits = pd.concat([fits, table("comparison-profiles", folder)], ignore_index=True)
    events = table("events", DERIVED)
    output = []
    for tic, obs in d.groupby("tic", sort=False):
        o = targets().loc[tic]
        s = summaries(events, tic)
        cycle = obs.cycle.to_numpy()
        future = design(o, cycle)
        reference = o.epoch_btjd + cycle * o.inner_days
        delta = future @ fixed_clock(o, s, 0.0)
        if not np.allclose(obs.btjd_constant, reference + delta / DAY, atol=1.0e-8, rtol=0):
            raise ValueError("Original clock mismatch")
        part = obs[["tic", "cycle", "planned_sector", "btjd_constant", "btjd_orbit", "shift_s"]].copy()
        for model in ("one", "outer"):
            f = fits[(fits.tic == tic) & (fits["mask"] == "all") & (fits.model == model)].set_index(
                "excluded"
            )
            full = f.loc[-1, "A"]
            epochs = future @ fixed_clock(o, s, full)
            omit = np.stack([future @ fixed_clock(o, s, a) - delta for a in f.drop(index=-1).A])
            part["btjd_" + model] = reference + epochs / DAY
            part[model + "_scale"] = full
            part[model + "_shift_s"] = epochs - delta
            part[model + "_min_omit_s"] = omit.min(axis=0)
            part[model + "_max_omit_s"] = omit.max(axis=0)
        output.append(part)
    return pd.concat(output, ignore_index=True)


def compare(tic, sector, obs, forecast):
    sample = forecast[forecast.tic == tic]
    d = obs[obs.cycle % 1 == 0].merge(sample, on=["tic", "cycle"], how="left", validate="one_to_one")
    if d.btjd_outer.isna().any() or d.btjd_one.isna().any():
        raise ValueError("Missing supplementary prediction")
    summary = dict(
        tic=tic,
        sector=sector,
        accepted=len(d),
        status="scored" if len(d) >= 5 else "insufficient coverage",
    )
    for name in ("one", "outer"):
        diff = (d.btjd - d["btjd_" + name]) * DAY
        d[name + "_error_s"] = diff
        summary[name + "_median_s"] = diff.median()
        summary[name + "_abs_median_s"] = abs(diff.median())
        summary[name + "_median_abs_s"] = diff.abs().median()
    return d, summary


def analyze(folder):
    d = predictions(folder)
    print(
        d[d.planned_sector > 0]
        .groupby(["tic", "planned_sector"])[
            ["shift_s", "one_shift_s", "outer_shift_s", "outer_min_omit_s", "outer_max_omit_s"]
        ]
        .median()
        .round(2)
        .to_string()
    )
    write_csv(d, folder / f"{BASENAME}.csv")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=RESULTS)
    analyze(parser.parse_args().out)
