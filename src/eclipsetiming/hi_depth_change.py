"""Changes by season and matched-epoch checks on the QLP aperture discrepancy."""

import argparse
from pathlib import Path

import numpy as np
import pandas as pd
from astropy.time import Time

from .core import BJD0, DERIVED, PRIMARY, RESULTS, table, write_csv

MEASURES = ["depth", "fwhm_min", "area_s", "shape_area_s"]


def estimates():
    f = table("hi-depth-fit", RESULTS)
    area = table("hi-depth-area", RESULTS)
    sectors = table("sectors", RESULTS)[["tic", "sector", "group"]]
    cols = ["tic", "sector", "source", "baseline", "phase"]
    summary = area.groupby(cols, as_index=False).area_s.median()
    n = (
        f[(f.part == "all") & ~f.edge]
        .merge(summary, on=cols, validate="one_to_one")
        .rename(columns={"area_fit_s": "shape_area_s"})
    )
    h = table("hi-depth-rebin", RESULTS)
    b = (
        h[(h.offset >= 0) & ~h.edge]
        .groupby(["tic", "sector", "phase", "baseline"], as_index=False)[
            ["area_med", "depth", "fwhm_min", "area_fit_s"]
        ]
        .median()
    )
    b = b.rename(columns={"area_med": "area_s", "area_fit_s": "shape_area_s"}).assign(source="matched30")
    q = n[n.source == "medium"]
    b = b.merge(
        q[["tic", "sector", "phase", "baseline", "btjd", "dt_s"]],
        on=["tic", "sector", "phase", "baseline"],
        validate="one_to_one",
    )
    z = pd.concat([n, b], ignore_index=True).merge(sectors, on=["tic", "sector"], validate="many_to_one")
    if len(z) != len(n) + len(b):
        raise ValueError("Sector join")
    z["year"] = Time(z.btjd.to_numpy(), BJD0, format="jd", scale="tdb").jyear
    return z


def line(x, y):
    coef = np.polyfit(x - x.mean(), y, 1)
    return coef[0]


def stats(d):
    x = d.year.to_numpy()
    groups = d.group.to_numpy()
    if len(np.unique(groups)) < 3:
        return
    for name in MEASURES:
        y = d[name].to_numpy()
        slope = line(x, y)
        predictions = []
        constant = []
        slopes = []
        for k in np.unique(groups):
            keep = groups != k
            m = line(x[keep], y[keep])
            reference = y[keep].mean()
            delta = y[~keep] - reference
            predictions.extend(delta - m * (x[~keep] - x[keep].mean()))
            constant.extend(delta)
            slopes.append(m)
        yield dict(
            measure=name,
            slope=slope,
            min_omit=np.min(slopes),
            max_omit=np.max(slopes),
            n=len(x),
            n_groups=len(set(groups)),
            elapsed=np.ptp(x),
            fixed_rms=np.sqrt(np.mean(np.square(constant))),
            trend_rms=np.sqrt(np.mean(np.square(predictions))),
            wins=int(np.sum(np.abs(predictions) < np.abs(constant))),
            first2=np.mean(y[:2]),
            last2=np.mean(y[-2:]),
            difference=np.mean(y[-2:]) - np.mean(y[:2]),
        )


def trends(all_data):
    rows = []
    cols = ["tic", "source", "baseline", "phase"]
    for key, d in all_data.groupby(cols):
        d = d.sort_values("btjd")
        tag = dict(zip(cols, key, strict=True))
        for mode, part in [("all", d), ("fast", d[d.dt_s < 240])]:
            if mode == "fast" and (len(part) == len(d) or key[1] == "matched30"):
                continue
            for row in stats(part):
                rows.append({**tag, "range": mode, **row})
    return pd.DataFrame(rows)


def qlp():
    d = table("hi-depth-area", RESULTS)
    q = d[(d.baseline == "local") & (d.tic == PRIMARY[0])]
    states = table("hi-depth-qlp", DERIVED)
    rows = []
    with np.load(DERIVED / "hi-depth-other.npz", allow_pickle=False) as cubes:
        for r in states[states.tic == PRIMARY[0]].itertuples():
            arrays = cubes[f"t{r.tic}_s{r.sector}"]
            med = np.median(arrays, axis=0)
            for phi in [0.0, 0.5]:
                sub = q[(q.sector == r.sector) & (q.phase == phi)]
                x = sub.pivot(index="cycle", columns="source", values="area_s")
                cols = ["medium", "box1", "box3", "box5", "qlp", "qdet", "qsmall", "qlarge", "qsys"]
                x = x[cols].dropna()
                if len(x) < 5:
                    raise ValueError("Few shared events")
                val = x.median()
                rows.append(
                    dict(
                        tic=r.tic,
                        sector=r.sector,
                        aperture=r.best,
                        phase=phi,
                        n=len(x),
                        raw_fraction1=med[0] / med[2],
                        raw_fraction3=med[1] / med[2],
                        qsmall_over_large=val.qsmall / val.qlarge,
                        qdet_over_large=val.qdet / val.qlarge,
                        **val.to_dict(),
                    )
                )
    return pd.DataFrame(rows)


def run(out):
    visits = estimates()
    result = trends(visits)
    m = qlp()
    print(
        result[(result.source == "medium") & (result.baseline == "local") & (result.phase == 0)]
        .round(4)
        .to_string(index=False)
    )
    print(m[m.phase == 0].round(3).to_string(index=False))
    write_csv(visits, out / "hi-depth-series.csv")
    write_csv(result, out / "hi-depth-change.csv")
    write_csv(m, out / "hi-depth-matched.csv")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out", type=Path, default=RESULTS)
    run(p.parse_args().out)
