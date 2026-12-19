"""Vary the training endpoint and weighting of earlier eclipses without changing the windows."""

import argparse
from pathlib import Path

import numpy as np
import pandas as pd

from .core import RESULTS, table, write_csv
from .orbit import rms, solve

SEASONS = {
    360951739: [(11, 12), (38, 39), (65, 66), (93,), (100,)],
    289095474: [(18, 19), (25,), (52,), (58, 59), (73,), (78, 79), (85, 86)],
}
KEYS = ["tic", "source", "shape"]
COLS = ["cycle", "z_s", "offset_s"]


def errors(train, test, scale, weight):
    if weight == "recent":
        train = train[train.season >= train.season.max() - 1]
    if weight == "event":
        ref = train[COLS]
    elif weight in ("sector", "season", "recent"):
        ref = train.groupby("season" if weight == "season" else "sector")[COLS].median()
    else:
        raise ValueError(weight)
    if train.season.max() >= test.season.min():
        raise ValueError("Training overlaps the score window")
    u = np.column_stack([np.ones(len(ref)), ref.cycle])
    x = np.column_stack([np.ones(len(test)), test.cycle])
    err = {}
    for label, a in [("constant", 0.0), ("outer", scale)]:
        coef = solve(u, ref.offset_s.to_numpy() - a * ref.z_s.to_numpy())
        err[label] = test.offset_s.to_numpy() - x @ coef - a * test.z_s.to_numpy()
    if train.season.nunique() >= 3:
        beta = solve(np.column_stack([u, ref.z_s]), ref.offset_s.to_numpy())
        err["free"] = test.offset_s.to_numpy() - np.column_stack([x, test.z_s]) @ beta
    return test[["sector", "season", "cycle"]].assign(**err, train_end=int(train.sector.max()))


def compare(d):
    result: dict[str, float] = {}
    for label, u in [
        ("events", d),
        ("visits", d.groupby("sector")[["constant", "outer", "free"]].median()),
    ]:
        result[label] = len(u)
        for name in ("constant", "outer", "free"):
            result[label + "_" + name + "_s"] = rms(u[name]) if u[name].notna().all() else np.nan
        better = abs(u.constant) - abs(u.outer)
        result[label + "_improved"] = sum(better > 0)
        result[label + "_worst_gain_s"] = min(better)
        if u.free.notna().all():
            result[label + "_free_improved"] = sum(abs(u.free) < abs(u.constant))
            result[label + "_outer_beats_free"] = sum(abs(u.outer) < abs(u.free))
    return result


def run(folder):
    old = table("early-training", RESULTS)
    later = table("early-events", RESULTS)
    coeff = table("early-clocks", RESULTS)
    data = pd.concat([old, later[later.model == "constant"][old.columns]], ignore_index=True)
    if data.duplicated(KEYS + ["sector", "cycle"]).any():
        raise ValueError("Repeated event")
    cols = KEYS + ["sector", "cycle"]
    later_index = later[later.model == "outer"].set_index(cols, verify_integrity=True).error_s
    clocks = coeff[coeff.model == "outer"].set_index(KEYS, verify_integrity=True)
    outcomes, rows = [], []
    for ident, d in data.groupby(KEYS):
        tic, source, shape = ident
        info = dict(tic=tic, source=source, shape=shape)
        season_ids = {sec: i for i, ss in enumerate(SEASONS[tic]) for sec in ss}
        if set(d.sector) != set(season_ids):
            raise ValueError("Unexpected TESS coverage")
        d = d.assign(season=d.sector.map(season_ids)).sort_values("cycle")
        scale = clocks.loc[ident, "scale"]
        for weight in ("sector", "season", "event", "recent"):
            rolling = []
            for count in range(3, len(SEASONS[tic])):
                z = errors(d[d.season < count], d[d.season >= count], scale, weight)
                if "free" not in z:
                    z["free"] = np.nan
                tag = dict(**info, weight=weight, training_seasons=count, mode="fixed")
                values = z.assign(**tag)
                if count == 3 and weight == "sector":
                    prior = later_index.reindex(values.set_index(cols).index)
                    if not np.allclose(prior, values.outer, rtol=0, atol=1e-5):
                        raise ValueError("Did not reproduce the earlier forecast")
                outcomes.append(dict(**tag, **compare(z)))
                rows.append(values)
                rolling.append(z[z.season == count])
            pool = pd.concat(rolling, ignore_index=True)
            if pool.duplicated(["sector", "cycle"]).any() or len(pool) != sum(d.season >= 3):
                raise ValueError("Updating control must score each later event exactly once")
            tag = dict(**info, weight=weight, training_seasons=3, mode="updating")
            outcomes.append(dict(**tag, **compare(pool)))
            rows.append(pool.assign(**tag))
    summary = pd.DataFrame(outcomes)
    write_csv(summary, folder / "early-checks.csv")
    write_csv(pd.concat(rows, ignore_index=True), folder / "early-check-events.csv")
    view = summary[(summary.source == "aperture") & (summary["shape"] == "trapezoid")]
    print(
        view[
            [
                "tic",
                "mode",
                "training_seasons",
                "weight",
                "events",
                "events_improved",
                "visits",
                "visits_improved",
                "visits_constant_s",
                "visits_outer_s",
                "visits_free_s",
            ]
        ]
        .round(2)
        .to_string(index=False)
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=RESULTS)
    run(parser.parse_args().out)
