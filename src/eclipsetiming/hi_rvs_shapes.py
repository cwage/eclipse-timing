"""Calibrate expected widths and relative amplitudes on Gaia RVS spectra alone."""

import argparse
from pathlib import Path

import numpy as np
import pandas as pd

from .core import DERIVED, PRIMARY, RESULTS, table, write_csv
from .hi_north_plan import NORTH
from .hi_photosphere import TEMP, cases, fit, key, rvs
from .hi_sed import WAVE


def variants(tic):
    a, b = TEMP[tic]
    for region, motion in [("full", True), ("full", False), ("calcium", True), ("metals", True)]:
        yield "all", "all", region, motion, a, b, 0.0, False
    yield "all", "all", "full", True, a, b, 0.0, True
    for x, y, z in (
        [(5500, 6000, 0.0), (6000, 6500, 0.0), (6500, 6000, 0.0), (6000, 6000, -0.5), (6000, 6000, 0.5)]
        if tic == 360951739
        else [
            (6000, 7600, 0.0),
            (6500, 7000, 0.0),
            (6500, 8000, 0.0),
            (7000, 8000, 0.0),
            (7600, 7600, 0.0),
            (6500, 7600, -0.5),
            (6500, 7600, 0.5),
        ]
    ):
        yield "all", "all", "full", True, x, y, z, False
    if tic == NORTH:
        for mask in ["unflagged", "all", "valid", "trim"]:
            for obs in ["all", "unflagged"]:
                if (mask, obs) != ("all", "all"):
                    yield mask, obs, "full", True, a, b, 0.0, False


def estimates(tic):
    for mask, obs, region, motion, a, b, z, separate in variants(tic):
        sp, i, paths, gamma = cases(tic, mask, obs)
        detector = rvs(sp, i, region, motion)
        for name, speed in paths.items():
            if name == "one" and separate:
                continue
            models = [key(b, z)] if name == "one" else [key(a, z), key(b, z)]
            details, _ = fit(detector, models, speed, gamma, separate=separate)
            yield dict(
                tic=tic,
                mask=mask,
                obs=obs,
                model=name,
                region=region,
                motion=motion,
                first=a,
                second=b,
                metal=z,
                separate=separate,
                n=len(i),
                **details,
            )


def calibrate(spectra, keys):
    a, b = [spectra[k] for k in keys]

    def ratio(lo, hi):
        sel = (WAVE >= lo) & (WAVE < hi)
        return a[sel].mean() / b[sel].mean()

    return np.array([ratio(495, 535), ratio(638, 675)]) / ratio(846.5, 869.5)


def convert(a, r):
    return a * r / (1 - a + a * r)


def predictions(data):
    p = table("hi-north-predictions", RESULTS)
    q = p[p.midpoint == "lmjm"]
    with np.load(DERIVED / "hi-hot-surfaces.npz") as archive:
        surf = {m: archive[m] for m in archive.files if not m.startswith("params_")}
    for s in data[
        (data.tic == NORTH) & (data.obs == "all") & (data.region == "full") & ~data.separate
    ].itertuples():
        two = s.model == "outer"
        k1 = key(s.first if two else s.second, s.metal)
        k2 = key(s.second, s.metal)
        factors = calibrate(surf, [k1, k2])
        group = q[(q["mask"] == s.mask) & (q.model == s.model)]
        if len(group) != 3:
            raise ValueError("Missing recorded positions")
        for arm, r in zip("BR", factors, strict=True):
            frac = convert(s.fraction, r)
            for e in group.itertuples():
                yield dict(
                    lmjm=e.lmjm,
                    signal=e.signal,
                    arm=arm,
                    model=s.model,
                    mask=s.mask,
                    motion=s.motion,
                    first=s.first,
                    second=s.second,
                    metal=s.metal,
                    k1=k1,
                    k2=k2,
                    gamma=s.gamma,
                    width1=s.width1,
                    width2=s.width2,
                    fraction_rvs=s.fraction,
                    fraction=frac,
                    velocity1=e.fast_shift + s.gamma - e.solar_kms,
                    velocity2=e.slow_shift + s.gamma - e.solar_kms,
                    separation=e.separation,
                )


def run(out):
    fit_rows = pd.DataFrame(f for tic in PRIMARY for f in estimates(tic))
    pred = pd.DataFrame(predictions(fit_rows))
    print(
        fit_rows.query("first==6500 and second==7600 and metal==0")
        .iloc[:, :19]
        .round(3)
        .to_string(index=False)
    )
    print(
        pred.query("first==6500 and second==7600 and metal==0 and signal and arm=='B'")
        .round(2)
        .to_string(index=False)
    )
    write_csv(fit_rows, out / "hi-rvs-shapes.csv")
    write_csv(pred, out / "hi-north-shapes.csv")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out", type=Path, default=RESULTS)
    run(p.parse_args().out)
