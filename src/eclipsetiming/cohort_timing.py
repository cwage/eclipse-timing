"""Test the Gaia wide orbit on sector epochs fixed by the spectroscopic screen."""

import argparse
from pathlib import Path

import numpy as np
import pandas as pd

from .core import AU, DAY, DERIVED, RESULTS, C, table, write_csv
from .orbit import orbit, rms, solve
from .physical import mass_function
from .timing import validate


def compare(d, star, o):
    group = d.group.to_numpy()
    n = d.cycle.to_numpy()
    offset = d.rv_offset_s.to_numpy()
    middle = np.median(offset)
    y = offset - middle
    time = star.rv_epoch + n * star.rv_days + middle / DAY
    z = orbit(o, time)[0]
    a = np.column_stack([np.ones_like(n), n - n.mean(), z])
    b = solve(a, y)
    fixed = validate(a[:, :2], y, group)
    wide = validate(a, y, group)
    removed = [solve(a[group != g], y[group != g])[2] for g in np.unique(group)]
    projected = o.semi_major_axis / o.parallax * abs(b[-1]) * np.sin(np.deg2rad(o.inclination))
    summary = dict(
        tic=star.name,
        source_id=star.source_id,
        eclipse_flag=star.eclipse_flag,
        n=len(d),
        groups=len(removed),
        outer_days=o.period,
        covered_orbits=np.ptp(time) / o.period,
        period_days=star.rv_days + b[1] / DAY,
        scale=b[-1],
        low=min(removed),
        high=max(removed),
        fixed_rms_s=rms(fixed),
        wide_rms_s=rms(wide),
        ratio=rms(fixed) / rms(wide),
        improved=sum(abs(wide) < abs(fixed)),
        projected_s=projected * AU / C,
        function_solar=mass_function(projected, o.period),
    )
    scores = d[["tic", "sector", "obsid", "cycle", "btjd", "group"]].assign(
        fixed_error_s=fixed, wide_error_s=wide, orbit_template_s=z
    )
    return summary, scores


def run(folder, relaxed=False):
    prefix = "cohort-relaxed" if relaxed else "cohort"
    candidates = table(f"{prefix}-selection", RESULTS)
    epochs = table(f"{prefix}-epochs", RESULTS)
    stars = table("cohort-stars", RESULTS).set_index("tic")
    catalog = table("cohort-orbits", DERIVED)
    orbital = catalog[catalog.solution_type == "Orbital"]
    results = []
    scores = []
    for c in candidates[candidates.timings].itertuples():
        d = epochs[epochs.tic == c.tic]
        o = orbital[orbital.source_id == c.source_id]
        if len(o) != 1:
            print(c.tic, "skipped", len(o), "Orbital solutions")
            continue
        row, err = compare(d, stars.loc[c.tic], o.iloc[0])
        results.append(row)
        scores.append(err)
    if not results:
        print("No unambiguous clocks pass the screening criteria")
        return
    summary = pd.DataFrame(results).sort_values(["groups", "ratio"], ascending=False)
    print(
        summary[
            [
                "tic",
                "eclipse_flag",
                "n",
                "groups",
                "outer_days",
                "scale",
                "fixed_rms_s",
                "wide_rms_s",
                "improved",
                "ratio",
            ]
        ]
        .round(3)
        .to_string(index=False)
    )
    write_csv(summary, folder / f"{prefix}-timing.csv")
    write_csv(pd.concat(scores, ignore_index=True), folder / f"{prefix}-scores.csv")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out", type=Path, default=RESULTS)
    p.add_argument("--relaxed", action="store_true")
    args = p.parse_args()
    run(args.out, args.relaxed)
