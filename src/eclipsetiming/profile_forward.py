"""Set the short ephemeris with earlier seasons only and forecast each later season."""

import argparse
from pathlib import Path

import numpy as np
import pandas as pd

from .core import DERIVED, PRIMARY, RESULTS, table, targets, write_csv
from .orbit import design, solve, summaries
from .profile_timing import locked
from .timing import groups


def forecast(x, y, g, delay, minimum=3):
    """Observed minus predicted for a known time-variable part of the ephemeris."""
    if x.shape != (len(y), 2) or not g.shape == y.shape == delay.shape:
        raise ValueError("Expected two short clock columns and one delay per visit")
    out = np.full_like(y, np.nan, dtype=float)
    for label in np.unique(g)[minimum:]:
        before = g < label
        keep = g == label
        beta = solve(x[before], y[before] - delay[before])
        out[keep] = y[keep] - (x[keep] @ beta + delay[keep])
    return out


def run(folder):
    fits, _ = locked(RESULTS)
    events = table("events", DERIVED)
    check = table("chronological", RESULTS)
    reports = []
    for tic in PRIMARY:
        o = targets().loc[tic]
        for kind in ("deep", "shallow"):
            d = summaries(events, tic, kind == "shallow")
            n = d.cycle.to_numpy()
            y = d.offset.to_numpy()
            x = design(o, n)
            g = groups(o, n)
            u = d.reset_index()[["sector", "cycle", "n", "offset"]].assign(tic=tic, kind=kind, season=g)
            u["constant_s"] = forecast(x[:, :2], y, g, np.zeros_like(y))
            for model in ("one", "outer"):
                fit = fits[
                    (fits.model == model) & (fits.tic == tic) & (fits["mask"] == "all")
                ].set_index("excluded")
                for i, p in fit.iterrows():
                    key = model + ("_s" if i == -1 else f"_drop{i}_s")
                    u[key] = forecast(x[:, :2], y, g, x[:, 2] * p.A)
            later = u[u.constant_s.notna()].copy()
            if kind == "deep":
                v = check[check.tic == tic]
                if not np.array_equal(later.sector, v.sector) or not np.allclose(
                    later.constant_s, v.fixed_error_s, atol=0.0001
                ):
                    raise ValueError("Original timing comparison changed")
            reports.append(later)
    report = pd.concat(reports, ignore_index=True)
    write_csv(report, folder / "profile-forward.csv")
    cols = ["constant_s", "one_s", "outer_s"]
    print(report[["tic", "kind", "sector", *cols]].round(1).to_string(index=False))
    print(report.groupby(["tic", "kind"])[cols].agg(lambda v: np.sqrt(np.mean(v**2))).round(2))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=RESULTS)
    run(parser.parse_args().out)
