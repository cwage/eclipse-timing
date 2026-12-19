"""Look for variability-induced motion in Gaia scans excluded from the orbit fit."""

import argparse
from pathlib import Path

import numpy as np
import pandas as pd

from .astrometry import basis, estimate, trajectory
from .core import DAY, DERIVED, RESULTS, table, targets, write_csv
from .ground import predict_phases
from .orbit import gaia_days, rms
from .predictions import fits
from .spectra import btjd, product


def collect(folder):
    scans = table("astrometry", folder)
    items = []
    for tic, o in targets().iterrows():
        phot = pd.DataFrame(product(o, "PHOTOMETRY"))
        matches = scans[scans.tic == tic].merge(phot, on="transit_id", how="left", validate="one_to_one")
        dt = btjd(pd.to_numeric(matches.g_obs_time, errors="coerce").to_numpy())
        lag = (gaia_days(dt) - matches.days.to_numpy()) * DAY
        if not np.isfinite(lag).all() or np.max(abs(lag)) > 3:
            raise ValueError("Unexpected times for matched Gaia transits")
        fields = matches[["tic", "transit_id"]].assign(btjd=dt, lag_s=lag)
        for k in ["g_flux", "g_flux_error", "g_n_obs", "bp_mag", "rp_mag"]:
            fields[k] = pd.to_numeric(matches[k], errors="coerce")
        items.append(fields)
    write_csv(pd.concat(items), folder / "scan-flux.csv")


def displacement(orbit_al, frac):
    """Return the along-scan shift per unit (1 - a_pair/a_light)."""
    return orbit_al * frac / (1 - frac)


def run(folder):
    events = table("events", DERIVED)
    scans = table("astrometry", DERIVED)
    data = scans.merge(table("scan-flux", DERIVED), on=["tic", "transit_id"], validate="one_to_one")
    report, detail = [], []
    for tic, o in targets().iterrows():
        d = data[data.tic == tic]
        phase = predict_phases(o, d.btjd.to_numpy(), events)[1]
        distance = (phase - np.rint(phase)) / o.sigma_phase
        eclipsed = abs(distance) <= 2
        out = ~eclipsed
        fit = estimate(d[out])[2]
        h = basis(d)
        model = trajectory(h, d.days.to_numpy(), fit[:3]) @ fit[3:]
        offset = d.al_mas.to_numpy() - model
        path = model - h @ fit[3:8]
        frac = 1 - d.g_flux.to_numpy() / d.g_flux[out].median()
        amp = abs(fits(o, events)[1][2])
        proj = displacement(path, frac)
        same, opposite = proj * (1 - amp), proj * (1 + amp)
        report.append(
            dict(
                tic=tic,
                training=sum(out),
                held=sum(eclipsed),
                abs_A=amp,
                outside_scat_mas=rms(offset[out]),
                zero_rms_mas=rms(offset[eclipsed]),
                same_rms_mas=rms((offset - same)[eclipsed]),
                opposite_rms_mas=rms((offset - opposite)[eclipsed]),
            )
        )
        detail.append(
            d[["tic", "transit_id", "btjd"]].assign(
                phase_sigma=distance,
                held=eclipsed,
                dim_pct=100 * frac,
                orbit_mas=path,
                residual_mas=offset,
                same_prediction_mas=same,
                opposite_prediction_mas=opposite,
            )
        )
    print(pd.DataFrame(report).round(4).to_string(index=False))
    write_csv(pd.DataFrame(report), folder / "photocentre.csv")
    write_csv(pd.concat(detail), folder / "photocentre-epochs.csv")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--prepare", action="store_true")
    parser.add_argument("--out", type=Path, default=RESULTS)
    args = parser.parse_args()
    if args.prepare:
        collect(DERIVED)
    else:
        run(args.out)
