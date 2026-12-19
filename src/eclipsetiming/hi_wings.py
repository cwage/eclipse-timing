"""Fit ingress and egress separately around the same eclipse clock."""

import argparse
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.optimize import least_squares

from .core import DAY, DERIVED, RESULTS, table, write_csv
from .hi_depth import data, intervals
from .hi_depth_shape import Template


def wing(x, y, dt, template, noise):
    def err(p):
        return p[0] * template.integrated(x, dt, stretch=p[1]) - y

    mod = template.integrated(x, dt)
    d = np.clip(mod @ y / (mod @ mod), 0.03, 8.0)
    result = least_squares(
        err,
        [d, 1.0],
        loss="soft_l1",
        f_scale=1.5 * max(0.015, noise),
        bounds=([0.001, 0.65], [12.0, 1.45]),
        x_scale=[d, 0.1],
        ftol=1.0e-10,
    )
    if not result.success or result.active_mask.any():
        raise ValueError("Unconstrained half-profile")
    return result.x


def sections(v, model, shift):
    events = list(intervals(v, which=(0.0,)))
    obs = np.concatenate([e.drop for e in events])
    x = np.concatenate([e.x for e in events])
    scale = np.median([e.noise for e in events])
    for key, sec in [("clock", 0.0), ("recentred", shift)]:
        z = x - sec / (v.period * DAY)
        fixed = model.integrated(z, v.dt_phase)
        for side, keep in [("in", z < 0), ("out", z >= 0)]:
            for name, y in [("real", obs), ("fixed", fixed)]:
                d, w = wing(z[keep], y[keep], v.dt_phase, model, scale)
                yield dict(
                    tic=v.tic,
                    sector=v.sector,
                    center=key,
                    shift_s=sec,
                    side=side,
                    signal=name,
                    samples=int(keep.sum()),
                    depth=d,
                    stretch=w,
                    half_min=0.5 * v.period * 1440 * w * model.fwhm(),
                )


def run(out):
    m = table("hi-depth-template", RESULTS)
    d = table("hi-depth-series", RESULTS)
    d = d[(d.phase == 0) & (d.source == "medium") & (d.baseline == "local")].set_index(["tic", "sector"])
    rows = []
    for rec in table("hi-depth-sectors", DERIVED).itertuples():
        q = m[(m.tic == rec.tic) & (m.phase == 0)]
        model = Template(q.node.to_numpy(), q.fraction.to_numpy())
        v = next(data(rec, ["medium"]))
        rows.extend(sections(v, model, d.loc[(v.tic, v.sector), "shift_s"]))
    w = pd.DataFrame(rows).join(d[["year", "group"]], on=["tic", "sector"], validate="many_to_one")
    if np.max(abs(w[w.signal == "fixed"].stretch - 1.0)) > 1.0e-6:
        raise ValueError("Half-profile test failed")
    slopes = []
    for (tic, center, side), q in w[w.signal == "real"].groupby(["tic", "center", "side"]):
        for omit in [-1, *q.group.unique()]:
            z = q[q.group != omit].sort_values("year")
            slopes.append(
                dict(
                    tic=tic,
                    center=center,
                    side=side,
                    omitted=omit,
                    depth_slope=np.polyfit(z.year - 2022, z.depth, 1)[0],
                    width_slope_s=np.polyfit(z.year - 2022, z.half_min, 1)[0] * 60,
                    change_s=60 * (z.half_min.iloc[-2:].mean() - z.half_min.iloc[:2].mean()),
                )
            )
    s = pd.DataFrame(slopes)
    print(s[s.omitted == -1].round(4).to_string(index=False))
    write_csv(w, out / "hi-wings.csv")
    write_csv(s, out / "hi-wings-change.csv")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out", type=Path, default=RESULTS)
    run(p.parse_args().out)
