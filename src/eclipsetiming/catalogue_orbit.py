"""Transfer Gaia's published two-orbit spectroscopic solution to TESS in light seconds."""

import argparse
from pathlib import Path

import numpy as np
import pandas as pd

from .cohort_pixels import forecasts
from .core import DAY, DERIVED, RAW, RESULTS, C, table, write_csv
from .fetch import rows, save
from .infrared import objects
from .orbit import gaia_days, kepler, rms, solve
from .survey_spectra import LEAD
from .timing import validate


def prepare(folder, download=True):
    file = RAW / "survey-multiple.csv"
    if not file.exists() and download:
        ids = ",".join(sorted(set(objects().source_id)))
        raw = rows(
            f"SELECT * FROM gaiadr4.nss_multiple_orbits WHERE source_id IN ({ids}) ORDER BY source_id"
        )
        save(file, raw)
    data = table("survey-multiple", RAW)
    if (
        len(data) != 1
        or data.iloc[0].source_id != forecasts().loc[LEAD].source_id
        or data.iloc[0].solution_type != "SB1SB1"
    ):
        raise ValueError("Multiple-orbit catalogue changed")
    keys = [
        "source_id",
        "solution_type",
        "rv_n_good_obs_primary",
        "bit_index",
        "correlations",
        "center_of_mass_velocity",
        "center_of_mass_velocity_error",
    ]
    for orbit in ["", "2"]:
        for col in [
            "period",
            "t_periastron",
            "arg_periastron",
            "eccentricity",
            "semi_amplitude_primary",
        ]:
            keys.extend([col + orbit, col + orbit + "_error"])
    write_csv(data[keys], folder / "spectroscopic-orbit.csv")


def component(o, days, suffix="2"):
    period = o["period" + suffix]
    tau = o["t_periastron" + suffix]
    e = o["eccentricity" + suffix]
    w = np.deg2rad(o["arg_periastron" + suffix])
    k = o["semi_amplitude_primary" + suffix]
    E = kepler(2 * np.pi * (days - tau) / period, e)
    x = np.cos(E) - e
    y = np.sin(E) * np.sqrt(1 - e * e)
    light_time = k * period * DAY * np.sqrt(1 - e * e) / (2 * np.pi * C)
    z = light_time * (x * np.sin(w) + y * np.cos(w))
    velocity = k * ((x * np.cos(w) - y * np.sin(w)) / (1 - e * np.cos(E)) + e * np.cos(w))
    return z, velocity


def run(folder):
    sb = table("spectroscopic-orbit", DERIVED).iloc[0]
    o = forecasts().loc[LEAD]
    rv = table("cohort-rvs", DERIVED)
    rv = rv[rv.source_id == o.source_id].copy()
    days = gaia_days(rv.btjd.to_numpy())
    inner = component(sb, days, "")[1]
    outer = component(sb, days)[1]
    predicted = inner + outer + sb.center_of_mass_velocity
    resid = rv.radial_velocity.to_numpy() - predicted
    print("Gaia two-orbit reconstruction RMS", round(rms(resid), 3), "km/s")
    write_csv(
        rv.assign(inner=inner, outer=outer, predicted=predicted, error_kms=resid),
        folder / "published-velocities.csv",
    )
    raw = table("cohort-pixel-scores", RESULTS)
    results = []
    detail = []
    for kind, d in raw[raw.tic == LEAD].groupby("kind"):
        n = d.cycle.to_numpy()
        g = d.group.to_numpy()
        y = d.offset.to_numpy()
        a = np.column_stack([np.ones_like(n), n])
        t = o.epoch_btjd + n * o.inner_days
        z = component(sb, gaia_days(t))[0]
        values = d.copy()
        for label, sign in [("constant", 0), ("spectroscopy", 1), ("reversed", -1)]:
            r = y - z * sign
            err = validate(a, r, g)
            values[label + "_s"] = err
            if sign == 1:
                values["delay_s"] = z
                values["observed_s"] = y - a @ solve(a, r)
            results.append(
                dict(
                    tic=LEAD,
                    kind=kind,
                    model=label,
                    n=len(n),
                    cv_rms_s=rms(err),
                    max_abs_s=max(abs(err)),
                    improved=sum(abs(err) < abs(d.fixed_s) - 1.0e-6),
                )
            )
        results.append(
            dict(
                tic=LEAD,
                kind=kind,
                model="astrometry_fitted",
                n=len(n),
                cv_rms_s=rms(d.wide_s),
                max_abs_s=max(abs(d.wide_s)),
                improved=sum(abs(d.wide_s) < abs(d.fixed_s)),
            )
        )
        detail.append(values)
    report = pd.DataFrame(results)
    print(report.round(2).to_string(index=False))
    write_csv(report, folder / "published-transfer.csv")
    write_csv(pd.concat(detail, ignore_index=True), folder / "published-sectors.csv")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--prepare", action="store_true")
    p.add_argument("--offline", action="store_true")
    p.add_argument("--out", type=Path)
    args = p.parse_args()
    if args.prepare:
        prepare(args.out or DERIVED, not args.offline)
    else:
        run(args.out or RESULTS)
