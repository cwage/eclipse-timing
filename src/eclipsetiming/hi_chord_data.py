"""Even eclipse profiles for conditional geometry fits, retaining exposure sampling."""

import argparse
from pathlib import Path

import numpy as np
import pandas as pd

from .core import DAY, DERIVED, RESULTS, table, write_csv
from .hi_depth import BASES, LA, data, intervals, limits

NBIN = 24
XS = ["x1", "x2", "x3"]


def summarize(x, y, edges):
    """Discard only excursions well above the observed scatter in a narrow phase bin."""
    for i, (lower, upper) in enumerate(zip(edges[:-1], edges[1:], strict=True)):
        use = (abs(x) >= lower) & (abs(x) < upper)
        if not np.any(use):
            continue
        loss = y[use]
        t = abs(x[use])
        delta = abs(loss - np.median(loss))
        keep = delta < max(0.3, 6 * 1.4826 * np.median(delta))
        if not np.any(keep):
            continue
        v = loss[keep]
        # Three equal-mass groups, splitting a data point between groups if needed.
        # This preserves the exact empirical mean position even for a single exposure.
        sums = np.r_[0.0, np.cumsum(np.sort(t[keep]))]
        nodes = np.diff(np.interp(np.linspace(0, len(v), 4), np.arange(len(sums)), sums)) * 3 / len(v)
        yield dict(
            bin=i,
            n=len(v),
            removed=len(loss) - len(v),
            x=np.mean(t[keep]),
            loss=v.mean(),
            scatter=v.std(ddof=1) if len(v) > 1 else np.nan,
            **dict(zip(XS, nodes, strict=True)),
        )


def sample(v, base, shift):
    events = list(intervals(v, base))
    for phi in LA:
        d = [e for e in events if e.cycle % 1 == phi]
        if len(d) < 3:
            continue
        phase = np.concatenate([e.x for e in d]) - shift / (v.period * DAY)
        drop = np.concatenate([e.drop for e in d])
        _, margin, _ = limits(v, base)
        edges = np.linspace(0.0, margin, NBIN + 1)
        for row in summarize(phase, drop, edges):
            yield dict(
                tic=v.tic,
                sector=v.sector,
                source=v.source,
                baseline=base,
                phase=phi,
                shift_s=shift,
                events=len(d),
                dt=v.dt_phase,
                **row,
            )


def run(out):
    f = table("hi-depth-fit", RESULTS)
    s = table("hi-depth-series", RESULTS)
    clocks = f[(f.part == "all") & (f.phase == 0) & ~f.edge].set_index(
        ["tic", "sector", "source", "baseline"]
    )
    years = s[(s.phase == 0) & (s.source == "medium") & (s.baseline == "local")][
        ["tic", "sector", "group", "year"]
    ]
    rows = []
    for rec in table("hi-depth-sectors", DERIVED).itertuples():
        for v in data(rec, ["medium", "small", "large", "pdc", "sap", "box3"]):
            for base in BASES if v.source == "medium" else ["local"]:
                delay = clocks.loc[(v.tic, v.sector, v.source, base), "shift_s"]
                rows.extend(sample(v, base, delay))
    d = pd.DataFrame(rows).merge(years, on=["tic", "sector"], how="left", validate="many_to_one")
    if d.year.isna().any() or d[XS].isna().any().any():
        raise ValueError("Incomplete profile")
    print(d.groupby(["tic", "source", "baseline"])[["n", "removed"]].sum())
    write_csv(d, out / "hi-chord-bins.csv")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out", type=Path, default=RESULTS)
    run(p.parse_args().out)
