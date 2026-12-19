"""Check the shape of the three RAVE lines using profiles trained only on Gaia."""

import argparse
from pathlib import Path

import numpy as np
import pandas as pd
from astropy.io import fits
from scipy.optimize import minimize_scalar

from . import lines
from .core import DERIVED, PRIMARY, RAW, RESULTS, C, table, targets, write_csv
from .orbit import solve
from .rave import OBSERVATION
from .spectra import Spectra, clock

AIR = np.array([8498.02, 8542.09, 8662.14])


def prepare():
    with fits.open(RAW / "rave.fits") as hd:
        if hd[0].header["ROI"] != OBSERVATION:
            raise ValueError("RAVE ID mismatch")
        h = hd["SPECTRUM"].header
        if h["CTYPE1"] != "LINEAR" or h["CUNIT1"] != "Angstrom" or h["NAXIS1"] != 984:
            raise ValueError("RAVE wavelength convention")
        w = h["CRVAL1"] + (np.arange(h["NAXIS1"]) + 1 - h["CRPIX1"]) * h["CDELT1"]
        spec = pd.DataFrame(
            dict(angstrom=w, flux=hd["SPECTRUM"].data.astype(float), err=hd["ERROR"].data.astype(float))
        )
    write_csv(spec, DERIVED / "rave-flux.csv")
    rows = [
        s
        for s in (RAW / "rave-ravedr6.tsv").read_text().splitlines()
        if s.strip() and not s.startswith("#")
    ]
    row = dict(zip(rows[0].split("\t"), [k.strip() for k in rows[-1].split("\t")], strict=True))
    if row["ObsID"] != OBSERVATION or row["Obs.date"] != "2012-05-27":
        raise ValueError("Unexpected RAVE observation")
    write_csv(
        pd.DataFrame(
            [
                {
                    k: row[k]
                    for k in [
                        "ObsID",
                        "RAJ2000",
                        "DEJ2000",
                        "Obs.date",
                        "Obs.st",
                        "Obs.end",
                        "Exp",
                        "HRV",
                        "e_HRV",
                        "S/N",
                        "R",
                    ]
                }
            ]
        ),
        DERIVED / "rave-observation.csv",
    )


def transfer(obs, s, fitted, first, second, window, rave_r=7500):
    """Compare separations, widths and relative depths. Register wavelengths once."""
    model = fitted.model
    key = "slow" if model == "at_timing_scale" else model
    pars = np.array([getattr(fitted, k) for k in lines.MODELS[key]])
    beta = lines.nuisance(lines.templates(pars, s, key)[0], s)
    blur = C / 2.35482 * np.sqrt(1 / rave_r**2 - 1 / 11500**2)
    width = np.array([fitted.s1, fitted.s2])
    combined = np.hypot(width, blur)
    shifts = np.array([first, second])
    pieces = []
    for j, line in enumerate(AIR):
        velocity = C * (obs.angstrom.to_numpy() / line - 1)
        keep = abs(velocity) < window
        v = velocity[keep]
        y, err = obs.flux.to_numpy()[keep], obs.err.to_numpy()[keep]
        pieces.append((v, y, err, beta[j, 2:] * width / combined))

    def score(delta, keep=None):
        loss = []
        for j, (v, y, err, depth) in enumerate(pieces):
            z = (v[:, None] + delta - shifts) / combined
            shape = np.exp(-0.5 * z * z) @ depth
            mat = np.column_stack((np.ones_like(y), v / window, -shape))
            coeff = solve(mat / err[:, None], y / err)
            if coeff[-1] < 0:
                coeff = np.r_[solve(mat[:, :2] / err[:, None], y / err), 0.0]
            pred = mat @ coeff
            loss.append(np.sum(((y - pred) / err) ** 2))
            if keep is not None:
                keep.append(
                    pd.DataFrame(dict(model=model, line=j, velocity=v, flux=y, err=err, predicted=pred))
                )
        return np.asarray(loss)

    fit = minimize_scalar(lambda x: score(x).sum(), bounds=(-35, 125), method="bounded")
    if not fit.success:
        raise RuntimeError(fit.message)
    output: list[pd.DataFrame] = []
    losses = score(fit.x, output)
    return dict(
        model=model,
        window=window,
        resolution=rave_r,
        registration_kms=fit.x,
        component_delta=first - second,
        weighted_sse=losses.sum(),
        line1=losses[0],
        line2=losses[1],
        line3=losses[2],
        pixels=sum(len(item) for item in output),
    ), pd.concat(output)


def run(folder):
    tic = PRIMARY[0]
    sp = Spectra.load(tic)
    phase, velocity, _ = clock(targets().loc[tic], sp.t, table("events", DERIVED))
    s = lines.prepare(sp, phase, velocity)
    obs = table("rave-flux", DERIVED)
    models = table("spectral-models", RESULTS)
    v = table("rave-predictions", RESULTS).set_index("model").mean_kms
    rows, pixels = [], []
    for fit in models[
        (models.tic == tic)
        & (models.family == "calcium")
        & models.model.isin(["co", "slow", "at_timing_scale"])
    ].itertuples():
        first = v["profile_" + fit.model]
        second = v.get("companion_" + fit.model, first)
        for window, r in [(225, 7500), (180, 7500), (270, 7500), (225, 6500), (225, 8500)]:
            row, d = transfer(obs, s, fit, first, second, window, r)
            rows.append(row)
            if window == 225 and r == 7500:
                pixels.append(d)
    report = pd.DataFrame(rows)
    print(report.round(2).to_string(index=False))
    write_csv(report, folder / "rave-shapes.csv")
    write_csv(pd.concat(pixels), folder / "rave-profiles.csv")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--prepare", action="store_true")
    parser.add_argument("--out", type=Path, default=RESULTS)
    args = parser.parse_args()
    if args.prepare:
        prepare()
    else:
        run(args.out)
