"""Out-of-season residuals and sensitivity of the conditional inclination fits."""

import argparse
from pathlib import Path

import numpy as np
import pandas as pd

from .core import PRIMARY, RESULTS, write_csv
from .hi_chord import DEFAULT, LIMB, Disk, get, solve


def residual(grid, y):
    """Raw residuals and what survives a free normalization per visit and eclipse kind.

    There is one common prediction per point, then a separate diagnostic
    after fitting the held-out amplitudes to the held-out observations.
    """
    out = []
    for sec in grid.epochs:
        held = grid.d.sector.to_numpy() == sec
        for primary in [True, False]:
            use = held & (grid.primary == primary)
            w = grid.w[use] ** 2
            obs = grid.y[use]
            model = y[use]
            factor = np.dot(w * obs, model) / np.dot(w * model, model)
            out.append(
                dict(
                    sector=sec,
                    phase=0.0 if primary else 0.5,
                    rms_ppm=1e4 * np.sqrt(np.average((obs - model) ** 2, weights=w)),
                    shape_ppm=1e4 * np.sqrt(np.average((obs - factor * model) ** 2, weights=w)),
                    factor=factor,
                )
            )
    return out


def variants(train, dilution, limb=LIMB):
    # Use only the training profiles. The best of three angle starts also
    # initializes the three nested fits on the identical training data.
    r, p = solve(train, dilution, "angle", limb)
    yield r, p
    for kind in ["constant", "scale", "both"]:
        yield solve(train, dilution, kind, limb, [p])


def cross(tic, dilution):
    d = get(tic)
    for season in d.group.unique():
        train = Disk(d[d.group != season])
        test = Disk(d[d.group == season])
        for r, p in variants(train, dilution):
            for e in residual(test, test.model(p, dilution)):
                yield dict(
                    tic=tic,
                    group=season,
                    dilution=dilution,
                    variant=r["variant"],
                    train_rms=r["rms_ppm"],
                    train_rate=r["di_deg_yr"],
                    train_scale=r["ds_yr"],
                    train_k=r["k"],
                    train_limit=r["rate_limit"],
                    boundary=r["boundary"],
                    **e,
                )


def sensitivity(tic, dilution):
    d = get(tic)
    for key, src, base, limb, precision in [
        ("doubled", "medium", "local", LIMB, 2),
        ("lower", "medium", "local", (0.35, 0.50), 1),
        ("higher", "medium", "local", (0.75, 0.90), 1),
        ("narrow", "medium", "narrow", LIMB, 1),
        ("wave", "medium", "wave", LIMB, 1),
        ("small", "small", "local", LIMB, 1),
        ("large", "large", "local", LIMB, 1),
        ("square", "box3", "local", LIMB, 1),
        ("sap", "sap", "local", LIMB, 1),
        ("pdc", "pdc", "local", LIMB, 1),
        ("spoc_dates", "medium", "local", LIMB, 1),
        ("fast", "medium", "local", LIMB, 1),
        ("no_30min", "medium", "local", LIMB, 1),
    ]:
        data = get(tic, src, base, fast=key == "fast")
        if key == "no_30min":
            data = d[d["dt"] < 0.01]
        if key == "spoc_dates":
            data = d[d.sector.isin(get(tic, "pdc").sector)]
        grid = Disk(data, precision)
        for r, p in variants(grid, dilution, limb):
            # Cross-check the numerical integration at each fitted parameter set.
            normal = Disk(data)
            delta = 1.0e4 * abs(grid.model(p, dilution, limb) - normal.model(p, dilution, limb))
            yield dict(
                test=key, source=src, baseline=base, n=len(grid.epochs), quadrature_ppm=delta.max(), **r
            )
        print(tic, key, "complete", flush=True)


def run(out):
    cv = pd.DataFrame([r for tic in PRIMARY for r in cross(tic, DEFAULT[tic])])
    print(
        cv.groupby(["tic", "variant"])[["rms_ppm", "shape_ppm"]]
        .agg(lambda x: np.sqrt(np.mean(x * x)))
        .round(2),
        flush=True,
    )
    write_csv(cv, out / "hi-chord-omissions.csv")
    c = pd.DataFrame([r for tic in PRIMARY for r in sensitivity(tic, DEFAULT[tic])])
    write_csv(c, out / "hi-chord-checks.csv")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out", type=Path, default=RESULTS)
    run(p.parse_args().out)
