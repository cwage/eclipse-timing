"""Neighbour flux budgets and Gaia photometry matched to TESS times."""

import argparse
from pathlib import Path

import numpy as np
import pandas as pd
from astropy.coordinates import SkyCoord

from .cohort_pixels import forecasts
from .core import DAY, DERIVED, RAW, table, write_csv
from .fetch import GAIA, get, rows, save
from .spectra import btjd, product


def fields():
    return pd.concat([forecasts("extra"), forecasts()])


def fetch():
    for tic, o in fields().iterrows():
        path = RAW / f"neighbours-{tic}.csv"
        if not path.exists():
            query = f"""SELECT source_id,ra,dec,pmra,pmdec,parallax,phot_g_mean_mag,bp_rp
 FROM gaiadr4.gaia_source WHERE 1=CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',{o.ra},{o.dec},0.04))
 ORDER BY phot_g_mean_mag"""
            raw = rows(query)
            if o.source_id.encode() not in raw:
                raise ValueError("Unknown field")
            save(path, raw)
        path = RAW / f"{o.source_id}-EPOCH_PHOTOMETRY.csv"
        if not path.exists():
            raw = get(
                GAIA,
                ID=o.source_id,
                RELEASE="Gaia DR4",
                FORMAT="csv",
                RETRIEVAL_TYPE="EPOCH_PHOTOMETRY",
                DATA_STRUCTURE="DATAMODEL_GAIA",
            )
            if (
                not raw.startswith(b"solution_id,source_id,transit_id,")
                or o.source_id.encode() not in raw
            ):
                raise ValueError("Unknown Gaia photometry")
            save(path, raw)


def prepare(folder):
    budgets = []
    fluxes = []
    for tic, o in fields().iterrows():
        stars = table(f"neighbours-{tic}", RAW)
        central = stars.source_id == o.source_id
        coords = SkyCoord(stars.ra, stars.dec, unit="deg")
        sep = coords.separation(SkyCoord(o.ra, o.dec, unit="deg")).arcsec
        if central.sum() != 1 or sep[central][0] > 0.01:
            raise ValueError("Gaia target position mismatch")
        flux = 100 * 10 ** (-0.4 * (stars.phot_g_mean_mag - stars[central].phot_g_mean_mag.item()))
        for rad in [10, 21, 30, 52.5, 55, 90]:
            nearby = (sep < rad) & ~central
            has = nearby & flux.notna()
            budgets.append(
                dict(
                    tic=tic,
                    radius_arcsec=rad,
                    n=nearby.sum(),
                    missing=nearby.sum() - has.sum(),
                    brightest_pct=flux[has].max() if has.any() else 0.0,
                    total_pct=flux[has].sum(),
                )
            )
        phot = pd.DataFrame(product(o, "PHOTOMETRY"))
        f = pd.to_numeric(phot.g_flux, errors="coerce")
        d = phot[f > 0].copy()
        frame = d[["transit_id", "g_flux", "g_flux_error", "g_n_obs"]].copy()
        for k in ["g_flux", "g_flux_error", "g_n_obs"]:
            frame[k] = pd.to_numeric(frame[k])
        frame["btjd"] = btjd(d.g_obs_time.astype(float))
        frame["tic"] = tic
        fluxes.append(frame.sort_values("btjd"))
    write_csv(pd.DataFrame(budgets), folder / "survey-field.csv")
    write_csv(pd.concat(fluxes, ignore_index=True), folder / "survey-gaia.csv")


def match_series(data, archive, tic, visits, aperture="series"):
    """Nearest accepted TESS exposure within half a cadence. Preserve repeated Gaia transits."""
    found = []
    for v in visits[(visits.tic == tic) & (visits.kept > 0)].itertuples():
        t, f = archive[f"t{tic}_s{v.sector}_{aperture}"][:, :2].T
        b = data.btjd.to_numpy()
        k = np.clip(np.searchsorted(t, b) - 1, 0, len(t) - 2)
        k = k + (abs(t[k + 1] - b) < abs(t[k] - b))
        lag = DAY * (t[k] - b)
        ok = abs(lag) <= v.cadence_s / 2
        if ok.any():
            found.append(
                data[ok].assign(
                    sector=v.sector, lag_s=lag[ok], tess_pct=100 * (f[k[ok]] / np.median(f) - 1)
                )
            )
    if not found:
        return None
    return pd.concat(found, ignore_index=True)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--fetch", action="store_true")
    p.add_argument("--prepare", action="store_true")
    p.add_argument("--out", type=Path, default=DERIVED)
    args = p.parse_args()
    if args.fetch:
        fetch()
    if args.prepare:
        prepare(args.out)
