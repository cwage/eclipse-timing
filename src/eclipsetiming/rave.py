"""Transfer Gaia velocity models to the date of an earlier RAVE observation."""

import argparse
from pathlib import Path

import numpy as np
import pandas as pd
from astropy.coordinates import SkyCoord, get_body_barycentric
from astropy.time import Time

from .core import BJD0, DAY, DERIVED, PRIMARY, RESULTS, C, table, targets, write_csv
from .ground import predict_phases
from .orbit import rms, solve
from .spectra import Spectra, ca_velocity, clock

OBSERVATION = "20120527_1259m74_069"
START, END = "2012-05-27T09:44:54", "2012-05-27T11:01:45"


def interval(o):
    t = Time([START, END], scale="utc").tdb
    obs = Time(np.linspace(t[0].jd, t[1].jd, 101), format="jd", scale="tdb")
    direction = SkyCoord(o.ra, o.dec, unit="deg").cartesian.xyz.value
    xyz = get_body_barycentric("earth", obs).xyz.to_value("km")
    return obs.jd - BJD0 + direction @ xyz / (DAY * C)


def run(folder):
    o = targets().loc[PRIMARY[0]]
    sp = Spectra.load(o.name)
    visits = interval(o)
    events = table("events", DERIVED)
    times = np.r_[sp.t, visits]
    phase, velocity, alpha = clock(o, times, events)
    linear = 2 * np.pi * predict_phases(o, times, events)[0]
    bins = np.arange(len(times)) < len(sp.t)
    out = []

    def add(model, rv, scatter):
        v = rv[~bins]
        out.append(
            dict(
                tic=o.name,
                obs=OBSERVATION,
                btjd=visits[50],
                model=model,
                mean_kms=np.trapezoid(v) / (len(v) - 1),
                low_kms=v.min(),
                high_kms=v.max(),
                training_rms_kms=scatter,
            )
        )

    for label, y in [("archive", sp.v), ("cores", ca_velocity(sp.flux))]:
        for name, q, a in [("short", linear, 0.0), ("free", phase, None), ("timing", phase, alpha)]:
            x = np.column_stack((np.ones(len(q)), -np.sin(q), np.cos(q)))
            if a is None:
                x = np.column_stack([x, velocity])
            trend = (a or 0.0) * velocity
            rv = trend + x @ solve(x[bins], y - trend[bins])
            add(label + "_" + name, rv, rms(y - rv[bins]))
    models = table("spectral-models", RESULTS)
    for m in models[
        (models.tic == o.name)
        & (models.family == "calcium")
        & models.model.isin(["co", "slow", "at_timing_scale"])
    ].itertuples():
        add("profile_" + m.model, m.gamma - m.K1 * np.sin(phase) + m.A * velocity, np.nan)
        if np.isfinite(m.B):
            add("companion_" + m.model, m.gamma + m.B * velocity, np.nan)
    report = pd.DataFrame(out)
    print(
        report[["model", "mean_kms", "low_kms", "high_kms", "training_rms_kms"]]
        .round(2)
        .to_string(index=False)
    )
    write_csv(report, folder / "rave-predictions.csv")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=RESULTS)
    run(parser.parse_args().out)
