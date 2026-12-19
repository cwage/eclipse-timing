"""Compare minutes of apparent timing change in both types of eclipse."""

import argparse
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import rankdata

from .core import RESULTS, table, write_csv
from .hi_wave import association, valid
from .orbit import solve

KINDS = ["error_s", "corrected_error_s", "smooth_bias_s", "empirical_bias_s", "slope_pct_hour"]


def pairs(d):
    main = d[d.phase == 0][["cycle", *KINDS]].copy()
    sec = d[d.phase == 0.5][["cycle", *KINDS]].copy()
    for name, diff in [("earlier", -0.5), ("later", 0.5)]:
        comp = sec.copy()
        comp.cycle -= diff
        main = main.merge(comp, on="cycle", suffixes=("", f"_{name}"), validate="one_to_one")
    for k in KINDS:
        main[k + "_mean"] = (main[k + "_earlier"] + main[k + "_later"]) / 2
    return main.sort_values("cycle")


def summary(q, kind, side):
    n = q.cycle.to_numpy()
    t = q[kind].to_numpy()
    r = q[kind + "_" + side].to_numpy()
    h = np.column_stack((np.ones(len(n)), n - n.mean()))
    xt = t - h @ solve(h, t)
    yt = r - h @ solve(h, r)
    corr = association(t, r)
    x = rankdata(t)
    y = rankdata(r)
    x -= x.mean()
    y -= y.mean()
    shift = np.array([x @ np.roll(y, i) for i in range(len(r))]) / (
        np.linalg.norm(x) * np.linalg.norm(y)
    )
    if abs(shift[0] - corr) > 1e-8:
        raise ValueError("Inconsistent rank calculation")
    cont = np.diff(n) == 1
    change = association(np.diff(t)[cont], np.diff(r)[cont]) if cont.sum() >= 4 else np.nan
    return dict(
        kind=kind,
        side=side,
        pairs=len(t),
        deep_sd=np.std(t),
        shallow_sd=np.std(r),
        rank=corr,
        lag_as_strong=sum(abs(shift) >= abs(shift[0]) - 1e-12),
        slope=np.polyfit(t, r, 1)[0],
        trend_removed_rank=association(xt, yt),
        step_pairs=cont.sum(),
        step_rank=change,
        spread_difference=np.std(t - r),
        spread_sum=np.std(t + r),
    )


def run(folder):
    obs = table("hi-wave-measurements", RESULTS)
    data = []
    comparisons = []
    for (method, order), s in obs[~obs.control].groupby(["method", "harmonics"]):
        q = pairs(valid(s))
        if len(q) < 4:
            raise ValueError("Too few paired eclipses")
        data.append(q.assign(method=method, harmonics=order))
        for key in KINDS:
            for side in ["earlier", "later", "mean"]:
                comparisons.append(dict(method=method, harmonics=order, **summary(q, key, side)))
    df = pd.DataFrame(comparisons)
    print(
        df.query("harmonics==3 and side=='mean' and kind in ['error_s','corrected_error_s']")[
            [
                "method",
                "kind",
                "pairs",
                "deep_sd",
                "shallow_sd",
                "rank",
                "lag_as_strong",
                "slope",
                "trend_removed_rank",
                "step_rank",
            ]
        ]
        .round(3)
        .to_string(index=False)
    )
    write_csv(pd.concat(data, ignore_index=True), folder / "hi-wave-pairs.csv")
    write_csv(df, folder / "hi-wave-correlation.csv")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out", type=Path, default=RESULTS)
    run(p.parse_args().out)
