"""Predicted line velocities for the external RAVE double-line table and the weak-line comparison."""

import argparse
from pathlib import Path

import numpy as np
import pandas as pd
from astropy.coordinates import SkyCoord, get_body_barycentric_posvel
from astropy.time import Time

from .core import DERIVED, PRIMARY, RESULTS, table, targets, write_csv
from .ground import predict_phases
from .hi_photosphere import shifts
from .orbit import orbit
from .profile_timing import locked
from .rave import END, START, interval

TIC = PRIMARY[0]


def config():
    obs = table("rave-observation", DERIVED).iloc[0]
    o = targets().loc[TIC]
    direction = SkyCoord(o.ra, o.dec, unit="deg").cartesian.xyz.value
    times = Time([START, END], scale="utc").tdb
    _, v = get_body_barycentric_posvel("sun", times)
    offset = obs.HRV + np.mean(direction @ v.xyz.to_value("km/s"))
    return o, interval(o), offset


def paths():
    o, t, offset = config()
    ph = predict_phases(o, t, table("events", DERIVED))[1]
    _, v = orbit(o, t)
    a = table("timing", RESULTS).query("tic==@TIC").scale.item()
    r = locked(RESULTS)[0]
    p = r[(r.tic == TIC) & r["mask"].eq("all") & r.model.isin(["one", "outer"])]
    for fit in p.itertuples():
        yield fit.model, fit.excluded, shifts(o, t, fit)
        if fit.excluded == -1 and fit.model == "outer":
            yield "tess", -1, np.stack([-fit.K * np.sin(2 * np.pi * ph) + a * v, fit.B * v])


def calibrated(region):
    d = table("hi-rvs-shapes", RESULTS)
    chosen = d[
        (d.tic == TIC)
        & d["mask"].eq("all")
        & d.obs.eq("all")
        & d.motion
        & d.region.eq(region)
        & ~d.separate
        & d["first"].eq(6000)
        & d["second"].eq(6000)
        & d.metal.eq(0.0)
    ]
    if set(chosen.model) != {"one", "outer"} or len(chosen) != 2:
        raise ValueError("Ambiguous model calibration")
    return chosen.set_index("model")


def predictions():
    _, t, offset = config()
    tracks = list(paths())
    for section in ["calcium", "full", "metals"]:
        q = calibrated(section)
        for name, omit, speed in tracks:
            r = q.loc["outer" if name == "tess" else name]
            shift = speed + r.gamma
            v = np.trapezoid(shift, axis=1) / (len(t) - 1)
            fast = v[0]
            slow = v[1] if len(v) == 2 else np.nan
            yield dict(
                model=name,
                omitted=omit,
                section=section,
                fast=fast,
                slow=slow,
                rv1=fast - offset,
                rv2=slow - offset,
                gap=fast - slow,
                offset=offset,
                lo=shift[0].min(),
                hi=shift[0].max(),
                width1=r.width1,
                width2=r.width2,
                relative1=r.fraction,
            )


def run(out):
    d = pd.DataFrame(predictions())
    print(d.query("omitted==-1").round(2).to_string(index=False))
    write_csv(d, out / "hi-rave-forecast.csv")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out", type=Path, default=RESULTS)
    run(p.parse_args().out)
