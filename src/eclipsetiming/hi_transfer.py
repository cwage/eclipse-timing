"""Predict the STEREO windows using only K2 and TESS timing, with or without Gaia."""

import argparse
from pathlib import Path

import numpy as np
import pandas as pd
from astropy.time import Time

from .core import BJD0, RESULTS, table, targets, write_csv
from .hi_compare import score
from .hi_fetch import TIC
from .hi_history import Schedule, evaluate
from .hi_leverage import nominal
from .orbit import design, rms, solve


def schedules(o):
    n, y = nominal()
    x = design(o, n)
    primary = table("velocity-coefficients", RESULTS)
    primary = primary[(primary.tic == TIC) & (primary.estimator == "pipeline") & ~primary.harmonic].iloc[
        0
    ]
    ans = {}
    for key, scale in [("constant", 0.0), ("velocity", primary.scale), ("photometry", solve(x, y)[2])]:
        a, b = solve(x[:, :2], y - scale * x[:, 2])
        ans[key] = Schedule(a, b, 0, scale)
    a, b, c = solve(np.column_stack([x[:, :2], n**2]), y)
    ans["quadratic"] = Schedule(a, b, c, 0.0)
    return ans


def forecast():
    o = targets().loc[TIC]
    n, y = nominal()
    z = design(o, n)[:, 2]
    windows = table("hi-windows")
    times = (
        Time(windows.start.to_list(), format="iso", scale="utc").tdb.jd
        - BJD0
        + windows.days.to_numpy() / 2
    )
    point = (times - o.epoch_btjd) / o.inner_days
    pred = design(o, point)[:, 2]
    coefficients = []
    expected = []
    for name, c in schedules(o).items():
        coefficients.append(
            dict(
                model=name,
                epoch_s=c.a,
                period_s=c.b,
                scale=c.k,
                quadratic_s=c.c,
                training_rms_s=rms(c.delay(n, z) - y),
            )
        )
        expected.append(
            windows[["visit", "side", "start", "days"]].assign(
                model=name, approximate_cycle=point, delay_min=c.delay(point, pred) / 60
            )
        )
    write_csv(pd.DataFrame(coefficients), RESULTS / "hi-transfer-models.csv")
    write_csv(pd.concat(expected, ignore_index=True), RESULTS / "hi-transfer-expected.csv")


def collect(visits):
    out = []
    for method in ["flux", "aperture"]:
        baseline = visits[(visits.model == "constant") & (visits.method == method)].set_index("visit")
        for name, s in visits[visits.method == method].groupby("model"):
            for label, test in [
                ("B", s.side == "b"),
                ("A", s.side == "a"),
                ("B07-10", s.visit.isin(["B07", "B08", "B09", "B10"])),
                ("A07-10", s.visit.isin(["A07", "A08", "A09", "A10"])),
                ("post_2014", s.role == "later"),
                ("all", s.side.isin(["a", "b"])),
            ]:
                group = s[test].set_index("visit")
                if len(group) == 0:
                    continue
                diff = group.fixed_gain - baseline.loc[group.index].fixed_gain
                stats = score(group.num.sum(), group.den.sum())
                out.append(
                    dict(
                        method=method,
                        model=name,
                        sample=label,
                        visits=len(group),
                        frames=group.frames.sum(),
                        fixed_better_count=sum(diff > 0),
                        delta_gain=diff.sum(),
                        min_omit=diff.sum() - diff.max(),
                        max_omit=diff.sum() - diff.min(),
                        **stats,
                    )
                )
    return pd.DataFrame(out)


def run(folder, selection):
    forecast()
    o = targets().loc[TIC]
    rec = evaluate(o, schedules(o), selection)
    out = collect(rec)
    write_csv(rec, folder / "hi-transfer-visits.csv")
    write_csv(out, folder / "hi-transfer-results.csv")
    print(out[(out["sample"].isin(["B", "A"])) & (out.method == "flux")].round(3).to_string(index=False))


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--predict", action="store_true")
    p.add_argument("--out", type=Path, default=RESULTS)
    p.add_argument("visits", nargs="*")
    args = p.parse_args()
    if args.predict:
        forecast()
    else:
        if args.visits and args.out.resolve() == RESULTS:
            p.error("A subset needs its own directory")
        run(args.out, args.visits)
