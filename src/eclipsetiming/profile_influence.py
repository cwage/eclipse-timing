"""Remove the two broadest valid spectra and propagate every date-block omission into TESS."""

import argparse
from pathlib import Path

import numpy as np
import pandas as pd

from .core import DERIVED, PRIMARY, RESULTS, table, targets, write_csv
from .gaia_profiles import evaluate_series, inputs
from .profile_timing import broadening, locked
from .velocity_clock import score


def trim(tic, params):
    d = inputs(tic, True)
    sample = params[(params.tic == tic) & params.valid]
    if not np.array_equal(sample.transit_id.astype("int64"), d.ids):
        raise ValueError("Visit order mismatch")
    omit = np.argsort(sample.vbroad.to_numpy())[-2:]
    keep = np.ones(len(d.ids), bool)
    keep[omit] = False
    return evaluate_series(tic, d.subset(keep), True)


def analyze(folder):
    params = table("gaia-width", DERIVED)
    products = [trim(tic, params) for tic in PRIMARY]
    outputs = [
        pd.DataFrame([row for sol in products for row in sol[i]]).assign(mask="trim") for i in (0, 1)
    ]
    freeze, _ = locked(folder)
    trimmed, vel = outputs
    vel["transit_id"] = vel.transit_id.astype(str)
    broad, _ = broadening(trimmed, vel)
    events = table("events", DERIVED)
    objects = targets()
    tests = []
    for p in pd.concat([freeze, trimmed]).itertuples():
        if p.model == "no_delay":
            continue
        for secondary in [False, True]:
            row, _ = score(objects.loc[p.tic], events, p.A, p.model, secondary)
            tests.append(dict(**row, mask=p.mask, omitted=p.excluded))
    scores = pd.DataFrame(tests)
    for frame, key in [
        (trimmed, "trimmed-profiles"),
        (broad, "trimmed-broadening"),
        (scores, "profile-influence"),
    ]:
        write_csv(frame, folder / f"{key}.csv")
    print(broad.query("model=='outer' and comparison=='outer'").round(3).to_string(index=False))
    print(
        scores.query("mask=='all' and source=='outer'")
        .groupby(["tic", "kind"])[["gaia_rms_s", "improved"]]
        .agg(["min", "max"])
        .round(2)
    )
    print(
        scores.query("omitted==-1 and mask=='trim' and kind=='deep'")[
            ["tic", "source", "scale", "gaia_rms_s", "improved"]
        ].round(3)
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=RESULTS)
    analyze(parser.parse_args().out)
