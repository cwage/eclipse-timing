"""Fit the times of known primary eclipses in a single, regularly sampled light curve."""

import argparse
import csv
import sys
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pandas as pd

from eclipsetiming.core import BJD0
from eclipsetiming.tess import measure


def timings(path: Path, period_days: float, epoch: float, width_min: float):
    """Use the same Gaussian fit as the TESS reduction, with times supplied in BJD TDB."""
    if not np.isfinite([period_days, epoch, width_min]).all() or period_days <= 0:
        raise ValueError("Supply finite numbers and a positive period in days")
    width = width_min / (1440 * period_days)
    if not 0 < width < 0.2:
        raise ValueError("The width must be positive and fit inside the 20% orbital window")
    data = pd.read_csv(path, usecols=["bjd_tdb", "relative_flux"], dtype=float)
    if len(data) < 7 or not np.isfinite(data.to_numpy()).all():
        raise ValueError("Supply at least seven rows of finite times and brightness measurements")
    t = data.bjd_tdb.to_numpy() - BJD0
    dt = np.diff(t)
    if np.any(dt <= 0):
        raise ValueError("Sort bjd_tdb in increasing order and remove duplicate times")
    flux = 1 + data.relative_flux.to_numpy()
    if np.median(flux) <= 0 or np.ptp(flux) == 0:
        raise ValueError(
            "Expected varying brightness with relative_flux measured from a baseline of zero"
        )
    # The fitter uses days since BJD0 and a Gaussian standard deviation in orbital cycles.
    star = SimpleNamespace(
        inner_days=period_days, epoch_btjd=epoch - BJD0, sigma_phase=width / np.sqrt(8 * np.log(2))
    )
    rows = []
    for r, _, _ in measure(star, t, flux, np.median(dt), primary_only=True):
        cycle = int(r["cycle"])
        # The least-squares fit permits a brightening. Neither that nor a
        # minimum on a search boundary gives a usable eclipse time.
        if r["depth_pct"] <= 0 or r["boundary"]:
            reason = "no_dip" if r["depth_pct"] <= 0 else "at_limit"
            rows.append((cycle, "", "", "", reason))
            continue
        rows.append(
            (cycle, f"{r['btjd'] + BJD0:.8f}", f"{r['offset_s']:.1f}", f"{r['depth_pct']:.2f}", "fit")
        )
    if not rows:
        raise ValueError(
            "No covered eclipses. Check the period, epoch and data on both sides of each dip"
        )
    return rows


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "csv", type=Path, help="CSV with bjd_tdb and relative_flux (0 = normal, -0.01 = 1%% dimmer)"
    )
    parser.add_argument("--period-days", type=float, required=True, help="Days between deep eclipses")
    parser.add_argument(
        "--epoch", type=float, required=True, help="Predicted midpoint of one deep eclipse in BJD TDB"
    )
    parser.add_argument(
        "--width-min", type=float, required=True, help="Full width at half depth in minutes"
    )
    args = parser.parse_args()
    try:
        rows = timings(args.csv, args.period_days, args.epoch, args.width_min)
    except (OSError, ValueError) as exc:
        parser.error(str(exc))
    writer = csv.writer(sys.stdout, lineterminator="\n")
    writer.writerow(["cycle", "mid_bjd_tdb", "offset_s", "depth_pct", "status"])
    writer.writerows(rows)


if __name__ == "__main__":
    main()
