"""Compare new TESScut observations with the fixed 2027 forecasts, without refitting."""

import argparse
from hashlib import sha256
from pathlib import Path

import numpy as np
import pandas as pd

from . import profile_predictions
from .core import DAY, RESULTS, cutout, ephemeris, table, targets, write_csv
from .fetch import tess
from .season114 import BASENAME, SECTOR, TIC
from .tess import extract, measure
from .velocity_clock import stars as all_stars

FROZEN = "2ccef79fccb3a58df1b1a2c1da0b64e477b16c737246c52a7beffc66cb7a9d1e"
SIGNED = "7d0da6ede29fc6cfddc388a944e6888c4c114dfca4886dcb814fbb6b4cc2c8d3"
PROFILES = "81da300009d1cc84a2d2dedb2954ff71c4ed5c65a34b7f3305886fa3c1a937fe"


def spectral_forecast():
    source = RESULTS / (profile_predictions.BASENAME + ".csv")
    if sha256(source.read_bytes()).hexdigest() != PROFILES:
        raise ValueError("Changed supplementary prediction")
    return table(profile_predictions.BASENAME, RESULTS)


def signed_forecast():
    if sha256((RESULTS / (BASENAME + ".csv")).read_bytes()).hexdigest() != SIGNED:
        raise ValueError("The separate signed forecast changed")
    return table(BASENAME, RESULTS)


def compare_signed(obs):
    forecast = signed_forecast()
    if set(obs.tic) != {TIC} or set(obs.sector) != {SECTOR}:
        raise ValueError("Different observing field")
    merged = obs.astype({"cycle": "float64"}).merge(
        forecast, on=["tic", "cycle"], how="left", validate="one_to_one"
    )
    if merged.kind.isna().any():
        raise ValueError("Eclipse absent from the fixed prediction file")
    rows = []
    for name in ("constant", "velocity", "fit"):
        merged[name + "_error_s"] = (merged.btjd - merged["btjd_" + name]) * DAY
    for kind in ("deep", "shallow"):
        section = merged[merged.kind == kind]
        row = dict(
            tic=TIC,
            sector=SECTOR,
            kind=kind,
            accepted=len(section),
            status="scored" if len(section) >= 5 else "insufficient coverage",
        )
        for name in ("constant", "velocity", "fit"):
            residual = section[name + "_error_s"]
            row[name + "_median_s"] = residual.median()
            row[name + "_abs_median_s"] = abs(residual.median())
            row[name + "_median_abs_s"] = residual.abs().median()
        rows.append(row)
    return merged, pd.DataFrame(rows)


def frozen():
    path = RESULTS / "predictions-2027.csv"
    if sha256(path.read_bytes()).hexdigest() != FROZEN:
        raise ValueError("Forecast differs from the 2026-12-19 record")
    return table("predictions-2027", RESULTS)


def compare(tic, sector, observations, forecast):
    """Score every measured primary. Ignore the schedule estimates when matching cycles."""
    sample = forecast[forecast.tic == tic]
    deep = observations[observations.cycle % 1 == 0].copy()
    merged = deep.merge(sample, on=["tic", "cycle"], how="left", validate="one_to_one")
    if merged[["btjd_orbit", "btjd_constant"]].isna().any().any():
        raise ValueError("A primary eclipse falls outside the forecast table")
    row = dict(
        tic=tic,
        sector=sector,
        accepted=len(merged),
        status="scored" if len(merged) >= 5 else "insufficient coverage",
    )
    for name in ["constant", "orbit"]:
        residual = (merged.btjd - merged["btjd_" + name]) * DAY
        merged[name + "_error_s"] = residual
        row[name + "_median_s"] = residual.median()
        row[name + "_abs_median_s"] = abs(residual.median())
        row[name + "_median_abs_s"] = residual.abs().median()
    return merged, row


def measured(o, sector, download):
    tic = o.name
    if download and (not cutout(tic, sector).exists() or not ephemeris(sector).exists()):
        tess(tic, o, future_sector=sector)
    meta, data = extract(tic, sector, o)
    if data is None or meta["kept"] < 7:
        return None
    good = data.use[:, 0]
    t = data.t[good]
    return pd.DataFrame(
        [
            dict(tic=tic, sector=sector, **obs)
            for obs, _, _ in measure(o, t, data.flux[good, 0], np.median(np.diff(t)))
        ]
    )


def run(sector, folder, download):
    forecast = frozen()
    profiles = spectral_forecast()
    plan = table("pointings", RESULTS)
    stars = targets()
    rows = []
    for target in plan[plan.sector == sector].itertuples():
        tic = target.tic
        o = stars.loc[tic]
        events = measured(o, sector, download)
        if events is None:
            rows.append(dict(tic=tic, sector=sector, accepted=0, status="no usable coverage"))
            continue
        if events.empty:
            rows.append(dict(tic=tic, sector=sector, accepted=0, status="no measured windows"))
            continue
        scored, row = compare(tic, sector, events, forecast)
        rows.append(row)
        write_csv(events, folder / f"observed-{tic}-s{sector}.csv")
        write_csv(scored, folder / f"errors-{tic}-s{sector}.csv")
        extra_events, extra_row = profile_predictions.compare(tic, sector, events, profiles)
        write_csv(extra_events, folder / f"spectral-errors-{tic}-s{sector}.csv")
        supplemental = pd.DataFrame([extra_row])
        print(supplemental.to_string(index=False))
        write_csv(supplemental, folder / f"spectral-scores-{tic}-s{sector}.csv")
    report = pd.DataFrame(rows)
    print(report.to_string(index=False))
    write_csv(report, folder / f"scores-s{sector}.csv")
    if sector == SECTOR:
        signed_forecast()
        extra = measured(all_stars().loc[TIC], sector, download)
        if extra is None or extra.empty:
            print(TIC, "insufficient coverage")
        else:
            detail, summary = compare_signed(extra)
            print(summary.to_string(index=False))
            write_csv(extra, folder / f"observed-{TIC}-s{sector}.csv")
            write_csv(detail, folder / f"errors-{TIC}-s{sector}.csv")
            write_csv(summary, folder / f"scores-{TIC}-s{sector}.csv")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("sector", type=int, choices=[114, 124])
    parser.add_argument("--out", type=Path, default=RESULTS / "followup")
    parser.add_argument(
        "--download", action="store_true", help="request the named sector from MAST and JPL"
    )
    args = parser.parse_args()
    run(args.sector, args.out, args.download)
