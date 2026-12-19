"""Score the prewritten clocks and cross-check the survey timing on the detector."""

import argparse
from pathlib import Path

import numpy as np
import pandas as pd

from .cohort_forecast import prediction
from .cohort_pixels import forecasts
from .core import DERIVED, RESULTS, table, write_csv
from .orbit import design, rms, solve, summaries
from .timing import groups, validate


def trial(o, events, secondary):
    s = summaries(events, o.name, secondary)
    if len(s) == 0:
        return None, None
    n = s.cycle.to_numpy()
    g = groups(o, n)
    y = s.offset.to_numpy()
    a = design(o, n)
    row = dict(
        tic=o.name,
        kind="shallow" if secondary else "deep",
        sectors=len(s),
        groups=len(np.unique(g)),
        events=s.n.sum(),
        depth_pct=s.depth.median(),
    )
    if len(np.unique(g)) < 4:
        return row, None
    fixed = validate(a[:, :2], y, g)
    wide = validate(a, y, g)
    folds = [solve(a[g != k], y[g != k])[-1] for k in np.unique(g)]
    row.update(
        scale=solve(a, y)[2],
        scale_min=min(folds),
        scale_max=max(folds),
        fixed_rms_s=rms(fixed),
        wide_rms_s=rms(wide),
        improved=sum(abs(wide) < abs(fixed)),
    )
    detail = s.reset_index().assign(tic=o.name, kind=row["kind"], group=g, fixed_s=fixed, wide_s=wide)
    return row, detail


def score(o, events, visits, tars):
    rows = []
    for v in visits.itertuples():
        d = events[(events.sector == v.sector) & (events.cycle % 1 == 0)]
        subset = "shared" if v.sector in tars else "later" if v.sector > 96 else "extra"
        row = dict(
            tic=o.name, sector=v.sector, sample=subset, status=v.status, n=len(d), enough=len(d) >= 5
        )
        if len(d):
            pred = prediction(o, d.cycle.to_numpy())
            y = d.offset_s.to_numpy()
            row.update(
                median_change_s=np.median(pred),
                fixed_s=np.median(y),
                wide_s=np.median(y - pred),
                fixed_mae_s=np.median(abs(y)),
                wide_mae_s=np.median(abs(y - pred)),
            )
        rows.append(row)
    return rows


def run(folder, prefix="cohort"):
    stars = forecasts(prefix)
    events = table(prefix + "-events", DERIVED)
    index = table("cohort-index", DERIVED)
    visits = table(prefix + "-visits", DERIVED)
    loc = table(prefix + "-stamps", DERIVED)
    scores, fits, details = [], [], []
    for tic, o in stars.iterrows():
        e = events[events.tic == tic]
        scores.extend(score(o, e, visits[visits.tic == tic], set(index[index.tic == tic].sector)))
        for secondary in [False, True]:
            row, detail = trial(o, e, secondary)
            if row is not None:
                m = loc[(loc.tic == tic) & (loc.kind == row["kind"])]
                row.update(
                    peak_inside=m.peak_in_aperture.sum(),
                    max_distance_arcsec=m.offset_arcsec.max(),
                    bounds=e[e.cycle % 1 == 0.5 * secondary].boundary.sum(),
                )
                fits.append(row)
            if detail is not None:
                details.append(detail)
    df = pd.DataFrame(scores)
    summary = pd.DataFrame(fits)
    write_csv(df, folder / f"{prefix}-predictions.csv")
    write_csv(summary, folder / f"{prefix}-pixel-fits.csv")
    if details:
        write_csv(pd.concat(details, ignore_index=True), folder / f"{prefix}-pixel-scores.csv")
    print(df[df["sample"] != "shared"].round(2).to_string(index=False))
    print(summary.round(3).to_string(index=False))


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out", type=Path, default=RESULTS)
    p.add_argument("--extra", action="store_true")
    args = p.parse_args()
    run(args.out, "extra" if args.extra else "cohort")
