"""Match public APOGEE DR17 visit times, forecast from the optical data, then score."""

import argparse
import hashlib
import io
from pathlib import Path
from urllib.parse import urlencode

import numpy as np
import pandas as pd
from astropy.coordinates import SkyCoord, get_body_barycentric
from astropy.time import Time

from .cohort_forecast import prediction
from .cohort_pixels import forecasts
from .core import BJD0, DAY, DERIVED, RAW, RESULTS, C, table, targets, write_csv
from .fetch import get, save
from .orbit import orbit, rms, solve

API = "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv"
DATE_COLS = ["APOGEE", "RAJ2000", "DEJ2000", "Date", "JD", "MJD", "Tel", "SNR"]
SPEED_COLS = ["VHelio", "e_RV", "BC", "Ncomp", "RVcomp1", "RVcomp2", "FlRV", "SFlag", "FWHMCC"]


def objects():
    chosen = pd.concat([forecasts(), forecasts("extra")])
    more = targets()
    return pd.concat([chosen, more[~more.index.isin(chosen.index)]])


def catalogue(tic, o, velocities=False, download=True):
    columns = DATE_COLS + (SPEED_COLS if velocities else [])
    kind = "data" if velocities else "dates"
    path = RAW / f"apogee-{kind}-{tic}.tsv"
    if not path.exists() and download:
        query = urlencode(
            {
                "-source": "III/286/allvis",
                "-c": f"{o.ra:.8f} {o.dec:.8f}",
                "-c.rs": "5",
                "-out": ",".join(columns),
                "-out.max": "1000",
            },
        )
        data = get(API + "?" + query)
        if b"III/286" not in data or b"#ERROR" in data:
            raise ValueError("Unrecognized APOGEE table")
        save(path, data)
    rows = [s for s in path.read_text().splitlines() if s and not s.startswith("#")]
    if not rows:
        return pd.DataFrame(columns=columns)
    if rows[0].split("\t") != columns:
        raise ValueError(f"Unexpected VizieR columns {rows[0]}")
    f = pd.read_csv(io.StringIO("\n".join([rows[0], *rows[3:]])), sep="\t", skipinitialspace=True)
    for key in ["APOGEE", "Tel"]:
        f[key] = f[key].str.strip()
    c = SkyCoord(f.RAJ2000.to_numpy(), f.DEJ2000.to_numpy(), unit="deg")
    sep = c.separation(SkyCoord(o.ra, o.dec, unit="deg")).arcsec
    return f.assign(tic=tic, separation_arcsec=sep).sort_values("JD")


def dates(folder, download=True):
    rows = []
    matched = []
    for tic, o in objects().iterrows():
        d = catalogue(tic, o, download=download)
        keep = d[d.separation_arcsec < 2] if len(d) else d
        rows.append(dict(tic=tic, within_5=len(d), within_2=len(keep), objects=keep.APOGEE.nunique()))
        if len(keep) and keep.APOGEE.nunique() == 1:
            matched.append(keep)
    idx = pd.DataFrame(rows)
    data = pd.concat(matched, ignore_index=True)
    if data.duplicated(["tic", "JD"]).any():
        raise ValueError("Duplicate visits")
    write_csv(idx, folder / "apogee-index.csv")
    write_csv(data, folder / "apogee-dates.csv")
    print(idx.to_string(index=False))


def to_btjd(o, jd):
    t = Time(jd, format="jd", scale="utc")
    xyz = get_body_barycentric("earth", t.tdb).xyz.to_value("km")
    direction = SkyCoord(o.ra, o.dec, unit="deg").cartesian.xyz.value
    return t.tdb.jd - BJD0 + (direction @ xyz) / (C * DAY)


def optical(o, t):
    rv = table("cohort-rvs", DERIVED)
    d = rv[rv.source_id == o.source_id]
    if not len(d):
        raise ValueError("No Gaia velocities for this match")

    def basis(epoch):
        phase = (
            epoch - o.epoch_btjd - prediction(o, (epoch - o.epoch_btjd) / o.inner_days) / DAY
        ) / o.inner_days
        angle = 2 * np.pi * phase
        return np.column_stack([np.ones_like(epoch), np.sin(angle), np.cos(angle)]), orbit(o, epoch)[1]

    x, v = basis(d.btjd.to_numpy())
    xx, vv = basis(t)
    y = d.radial_velocity.to_numpy()
    rows = []
    for key, a in [("inner", 0.0), ("wide", None), ("timing", o.scale)]:
        if a is None:
            a = solve(np.column_stack([x, v]), y)[-1]
        fit = solve(x, y - a * v)
        predicted = xx @ fit + a * vv
        training = rms(y - a * v - x @ fit)
        rows.append(
            pd.DataFrame(
                dict(
                    model=key,
                    A=a,
                    training_n=len(d),
                    gamma_kms=fit[0],
                    K_kms=np.hypot(*fit[1:]),
                    training_rms_kms=training,
                    predicted_kms=predicted,
                )
            )
        )
    return rows


def forecast(folder):
    appointments = table("apogee-dates", DERIVED)
    stars = objects()
    out = []
    for tic, d in appointments.groupby("tic"):
        o = stars.loc[tic]
        if not np.isfinite(o.scale):
            print(tic, "outside survey clocks")
            continue
        jd = d.JD.to_numpy()
        for interpretation, t in [("UTC", to_btjd(o, jd)), ("BJD_TDB", jd - BJD0)]:
            for frame in optical(o, t):
                out.append(frame.assign(tic=tic, time_scale=interpretation, JD=jd, btjd=t))
    report = pd.concat(out, ignore_index=True)
    write_csv(report, folder / "infrared-predictions.csv")
    print(
        report[report.time_scale == "UTC"]
        .groupby(["tic", "model"])
        .predicted_kms.agg(["min", "max", "size"])
    )


FORECAST = "3577e9604ddf2faae464ab06fd180cf14ccfe842e20032b1778dd0766e217b8d"


def read_visits(folder, download=True):
    d = table("apogee-dates", DERIVED)
    measured = []
    stars = objects()
    for tic, sub in d.groupby("tic"):
        v = catalogue(tic, stars.loc[tic], velocities=True, download=download)
        use = v[v.APOGEE.isin(sub.APOGEE)]
        if not np.array_equal(use.JD.to_numpy(), sub.JD.to_numpy()):
            raise ValueError("APOGEE dates differ")
        measured.append(use)
    write_csv(pd.concat(measured, ignore_index=True), folder / "apogee-visits.csv")


def score(folder):
    if hashlib.sha256((RESULTS / "infrared-predictions.csv").read_bytes()).hexdigest() != FORECAST:
        raise ValueError("Infrared prediction differs")
    d = table("infrared-predictions", RESULTS)
    obs = table("apogee-visits", DERIVED)
    f = d.merge(obs, on=["tic", "JD"], how="left", validate="m:1")
    f["error_kms"] = f.VHelio - f.predicted_kms
    summary = []
    for (tic, k, scale), block in f.groupby(["tic", "model", "time_scale"]):
        x = block.dropna(subset=["error_kms"])
        err = x.error_kms.to_numpy()
        summary.append(
            dict(
                tic=tic,
                model=k,
                time_scale=scale,
                n=len(err),
                median_abs_kms=np.median(abs(err)),
                rms_kms=rms(err),
                offset_kms=err.mean(),
                scatter_kms=rms(err - err.mean()),
                correlation=x.predicted_kms.corr(x.VHelio),
            )
        )
    report = pd.DataFrame(summary)
    print(report.round(3).to_string(index=False))
    write_csv(report, folder / "infrared-scores.csv")
    write_csv(f, folder / "infrared-visits.csv")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--dates", action="store_true")
    p.add_argument("--offline", action="store_true")
    p.add_argument("--visits", action="store_true")
    p.add_argument("--score", action="store_true")
    p.add_argument("--out", type=Path)
    args = p.parse_args()
    if args.dates:
        dates(args.out or DERIVED, not args.offline)
    elif args.visits:
        read_visits(args.out or DERIVED, not args.offline)
    elif args.score:
        score(args.out or RESULTS)
    else:
        forecast(args.out or RESULTS)
