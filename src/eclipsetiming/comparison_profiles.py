"""Run the same Gaia-only spectral comparison on every remaining field with archived spectra."""

import argparse
from pathlib import Path

import numpy as np
import pandas as pd

from .core import DERIVED, PRIMARY, RESULTS, table, write_csv
from .gaia_profiles import Series, evaluate_series
from .gaia_width import archive_width
from .line_templates import prepare
from .orbit import PARAM, orbit
from .profile_timing import broadening
from .spectra import Spectra, search
from .spectral_tests import blocks
from .velocity_clock import score, stars


def inputs(tic, o):
    sp = Spectra.load(tic)
    z, v = orbit(o, sp.t)
    sample = prepare(sp, np.zeros(len(sp.t)), v)
    peak = 1 / search(sp.t, sp.v)[0]
    return Series(
        sample, sp.t, z, blocks(sp.t), sp.transit, sp.v, float(sp.t.mean()), float(np.ptp(sp.t)), peak
    )


def compare(objects, clocks, broad):
    events = pd.concat(
        [
            table("events", DERIVED),
            table("cohort-events", DERIVED).query("tic!=289095474"),
            table("extra-events", DERIVED),
        ],
        ignore_index=True,
    )
    if events.duplicated(["tic", "sector", "cycle"]).any():
        raise ValueError("Duplicate eclipse")
    records = []
    params = table("comparison-width", DERIVED)
    for tic, o in objects.iterrows():
        obs = clocks[clocks.tic == tic]
        estimates = obs[obs.excluded == -1].set_index("model")
        s = estimates.loc["one"]
        d = estimates.loc["outer"]
        f = obs[(obs.excluded >= 0) & (obs.model == "outer")]
        first, _ = score(o, events, s.A, "one")
        second, _ = score(o, events, d.A, "outer")
        row = dict(
            tic=tic,
            spectra=int(d.n),
            period=d.period,
            period_difference_s=(d.period - o.inner_days) * 86400,
            single=s.A,
            double=d.A,
            other=d.B,
            opposite=(d.A * d.B < 0),
            edge=d.at_boundary,
            folds_edge=int(f.at_boundary.sum()),
            low=d.low,
            high=d.high,
            spectra_gain_pct=d.gain_pct,
            better=int(d.groups_better),
            groups=len(f),
            valid_widths=sum((params.tic == tic) & params.valid),
            seasons=first["seasons"],
            short_rms=first.get("linear_rms_s", np.nan),
            single_rms=first.get("gaia_rms_s", np.nan),
            double_rms=second.get("gaia_rms_s", np.nan),
            tess=second.get("free_scale", np.nan),
        )
        b = broad[
            (broad.tic == tic)
            & (broad.model == "outer")
            & (broad.power == 2)
            & (broad.comparison == "outer")
        ]
        if len(b):
            row.update(
                width_gain_pct=b.gain_pct.item(),
                width_improved=b.better.item(),
                width_groups=b.groups.item(),
            )
        records.append(row)
    return pd.DataFrame(records)


def sample():
    return stars().drop(index=list(PRIMARY))


def analyze(folder):
    objs = sample()
    solutions = [evaluate_series(tic, inputs(tic, o), False) for tic, o in objs[list(PARAM)].iterrows()]
    clocks = pd.DataFrame([r for a, _ in solutions for r in a])
    speeds = pd.DataFrame([r for _, b in solutions for r in b])
    speeds["transit_id"] = speeds.transit_id.astype(str)
    systems = table("comparison-width", DERIVED)
    broad, entries = broadening(clocks, speeds, objs, systems)
    summary = compare(objs, clocks, broad)
    for k, df in [
        ("profiles", clocks),
        ("speeds", speeds),
        ("broadening", broad),
        ("widths", entries),
        ("tests", summary),
    ]:
        write_csv(df, folder / f"comparison-{k}.csv")
    print(summary.round(3).to_string(index=False))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=RESULTS)
    parser.add_argument("--prepare", action="store_true")
    args = parser.parse_args()
    if args.prepare:
        write_csv(archive_width(sample()), DERIVED / "comparison-width.csv")
    else:
        analyze(args.out)
