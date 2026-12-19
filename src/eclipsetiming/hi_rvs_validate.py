"""Predict spectra at held dates, using the component velocities trained on the remaining dates."""

import argparse
from dataclasses import replace
from pathlib import Path

import numpy as np
import pandas as pd

from .core import PRIMARY, RESULTS, targets, write_csv
from .hi_photosphere import TEMP, fit, key, positions, rvs, shifts
from .profile_timing import locked
from .spectral_tests import blocks


def selection(d, i):
    return replace(d, x=d.x[i], depth=d.depth[i], basis=d.basis[i], scale=d.scale[i], weight=d.weight[i])


def predict(d, rows, models, speed, fit_result):
    weights = np.array([fit_result["strength1"], fit_result["strength2"]])[: len(speed)]
    width = np.array([fit_result["width1"], fit_result["width2"]])[: len(speed)]
    shapes = d.components(models, speed, fit_result["gamma"], width)
    residual = d.depth - np.einsum("i,ijk->jk", weights, shapes)
    # Reuse only the mean spectrum of the training transits. Continuum parameters
    # are projected out independently on each date, also for the null model.
    plain = replace(d, motion=False)
    difference = plain.project(residual)
    mean = 0.0
    if d.motion:
        mean = (d.scale[rows] @ difference[rows]) / np.sum(d.scale[rows] ** 2)
    return difference - d.scale[:, None] * np.atleast_1d(mean)


def variants(tic, extra):
    t1, t2 = TEMP[tic]
    for region in ["full", "metals"]:
        for motion in [False, True]:
            yield "base", region, motion, 380, t1, t2, 0.0
    if extra:
        for cut in [470, 570]:
            yield "mask", "metals", True, cut, t1, t2, 0.0
        for a, b, metal in (
            [
                (5500, 5500, 0.0),
                (6000, 6500, 0.0),
                (6500, 6000, 0.0),
                (6000, 6000, -0.5),
                (6000, 6000, 0.5),
            ]
            if tic == 360951739
            else [
                (6000, 8000, 0.0),
                (7000, 7400, 0.0),
                (7600, 7600, 0.0),
                (6500, 7600, -0.5),
                (6500, 7600, 0.5),
            ]
        ):
            yield "atmosphere", "metals", True, 380, a, b, metal
        yield "centres", "calcium", True, 380, t1, t2, 0.0


def paths(o, t, subset, compare):
    records = {r.model: r for r in subset.itertuples()}
    a = shifts(o, t, records["one"])
    b = shifts(o, t, records["outer"])
    yield "one", a
    yield "outer", b
    if compare:
        yield "static", np.array([b[0], b[1] * 0])
        yield "opposite", np.array([b[0], -b[1]])
        yield "fast", b[:1]


def source(tic, profiles, extra):
    sp, info = positions(tic)
    g = blocks(sp.t)
    p = profiles[(profiles.tic == tic) & (profiles["mask"] == "all")]
    o = targets().loc[tic]
    for label, region, motion, cut, a, b, m in variants(tic, extra):
        d = rvs(sp, np.arange(len(sp.t)), region, motion, cut=cut)
        compare = motion and (extra or label == "base")
        for j in np.unique(g):
            records = p[p.excluded == j]
            test = g == j
            train = ~test
            part = selection(d, train)
            if not records.n.eq(train.sum()).all():
                raise ValueError("Wrong dates in the excluded Gaia block")
            meta = dict(
                tic=tic,
                case=label,
                region=region,
                motion=motion,
                cut=cut,
                temp1=a,
                temp2=b,
                metal=m,
                excluded=j,
            )
            for name, speed in paths(o, sp.t, records, compare):
                keys = [key(b, m)] if name == "one" else [key(a, m), key(b, m)][: len(speed)]
                guess = 20.0 if tic == 360951739 else -7.0
                f, _ = fit(part, keys, speed[:, train], guess)
                err = predict(d, train, keys, speed, f)
                for ix in np.flatnonzero(test):
                    yield dict(
                        **meta,
                        model=name,
                        transit_id=sp.transit[ix],
                        btjd=sp.t[ix],
                        wide_flag=info.width_outlier.iloc[ix],
                        held_rss=err[ix] @ err[ix],
                        **f,
                    )
        print("Checked", tic, label, region, motion, cut, a, b, m, flush=True)


def summarize(data):
    fields = ["tic", "case", "region", "motion", "cut", "temp1", "temp2", "metal"]
    for k, d in data.groupby(fields):
        settings = dict(zip(fields, k, strict=True))
        loss = d.pivot(index=["excluded", "transit_id", "wide_flag"], columns="model", values="held_rss")
        if loss.isna().any().any():
            raise ValueError("Incomplete velocity comparison")
        for alt in loss.columns:
            if alt == "outer":
                continue
            delta = loss[alt] - loss.outer
            group = delta.groupby(level=0).sum()
            use = ~delta.index.get_level_values("wide_flag").to_numpy()
            yield dict(
                **settings,
                other=alt,
                transits=len(loss),
                better=sum(delta > 0),
                blocks=len(group),
                wins=sum(group > 0),
                gain=delta.sum(),
                gain_pct=100 * delta.sum() / loss[alt].sum(),
                min_omit=delta.sum() - group.max(),
                max_omit=delta.sum() - group.min(),
                no_outliers=delta[use].sum(),
                best_block=group.idxmax(),
                worst_block=group.idxmin(),
            )


def run(out, extra=True):
    profiles, _ = locked(RESULTS)
    d = pd.DataFrame(row for tic in PRIMARY for row in source(tic, profiles, extra))
    result = pd.DataFrame(summarize(d))
    print(result.query("case=='base'").round(3).to_string(index=False))
    write_csv(d, out / "hi-rvs-validation-visits.csv")
    write_csv(result, out / "hi-rvs-validation.csv")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out", type=Path, default=RESULTS)
    p.add_argument("--base", action="store_true")
    args = p.parse_args()
    if args.base and args.out.resolve() == RESULTS:
        p.error("Use separate directory for partial results")
    run(args.out, not args.base)
