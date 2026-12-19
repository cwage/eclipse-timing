"""Gaia G, BP and RP at individual transits, with any blends recorded by the instrument."""

import argparse
import io
import re

import numpy as np
import pandas as pd
from astropy.coordinates import SkyCoord

from .core import DAY, DERIVED, targets, write_csv
from .fetch import GAIA, get, rows, save
from .hi_other import OLDER
from .spectra import btjd, numbers, product

BANDS = ("g", "bp", "rp")
GROUPS = ("untreated_blending", "untreated_contaminating", "treated_blending", "treated_contaminating")
COLUMNS = [f"{band}_{group}" for band in BANDS[1:] for group in GROUPS]


def parse_crowd(raw, o):
    a = pd.read_csv(io.BytesIO(raw), dtype={"source_id": str, "transit_id": str})
    if (
        not a.source_id.eq(o.source_id).all()
        or not a.transit_id.is_unique
        or not set(a.transit_id).issubset({r["transit_id"] for r in product(o, "PHOTOMETRY")})
    ):
        raise ValueError("Unexpected XP crowding transits")
    return a


def crowd(o, download):
    path = OLDER / f"crowding-{o.name}.csv"
    if download and not path.exists():
        raw = get(
            GAIA,
            ID=o.source_id,
            RELEASE="Gaia DR4",
            FORMAT="csv",
            RETRIEVAL_TYPE="EPOCH_SPECTRUM_XP_CROWDING",
            DATA_STRUCTURE="DATAMODEL_GAIA",
        )
        parse_crowd(raw, o)
        save(path, raw)
    return parse_crowd(path.read_bytes(), o)


def listed(d):
    for r in d.itertuples():
        for k in COLUMNS:
            field = getattr(r, k + "_sources")
            if pd.isna(field):
                continue
            ids = re.findall(r"[0-9]+", str(field))
            if any(len(i) < 8 for i in ids):
                raise ValueError("Invalid crowding source ID")
            for i in ids:
                yield dict(
                    transit_id=r.transit_id, kind=k, source_id=i, group_flux=getattr(r, k + "_flux")
                )


def neighbours(o, d, download):
    names = pd.DataFrame(list(listed(d)), columns=["transit_id", "kind", "source_id", "group_flux"])
    ids = sorted(set(names.source_id))
    if not ids:
        return names
    path = OLDER / f"crowding-sources-{o.name}.csv"
    if download and not path.exists():
        raw = rows(
            "SELECT source_id,ra,dec,phot_g_mean_mag,phot_bp_mean_mag,phot_rp_mean_mag "
            "FROM gaiadr4.gaia_source WHERE source_id IN (" + ",".join(ids) + ")"
        )
        save(path, raw)
    cat = pd.read_csv(path, dtype={"source_id": str})
    if not set(cat.source_id) <= set(ids):
        raise ValueError("Invalid list of neighbours")
    all_path = OLDER / f"crowding-all-{o.name}.csv"
    if download and not all_path.exists():
        raw = rows(
            "SELECT a.source_id,a.ra,a.dec,b.phot_g_mean_mag,b.phot_bp_mean_mag,b.phot_rp_mean_mag "
            "FROM gaiadr4.all_source_astrometry AS a JOIN gaiadr4.all_source_photometry AS b "
            "ON a.source_id=b.source_id WHERE a.source_id IN (" + ",".join(ids) + ")"
        )
        check = pd.read_csv(io.BytesIO(raw), dtype={"source_id": str})
        if not set(check.source_id) <= set(ids) or not check.source_id.is_unique:
            raise ValueError("Crossmatch failed")
        save(all_path, raw)
    extended = pd.read_csv(all_path, dtype={"source_id": str})
    if not set(extended.source_id) <= set(ids):
        raise ValueError("Invalid all-source response")
    extended["in_main"] = extended.source_id.isin(cat.source_id)
    cat = pd.concat(
        [extended, cat[~cat.source_id.isin(extended.source_id)].assign(in_main=True)], ignore_index=True
    )
    if len(cat):
        pos = SkyCoord(cat.ra.to_numpy(), cat.dec.to_numpy(), unit="deg")
        cat["sep_arcsec"] = pos.separation(SkyCoord(o.ra, o.dec, unit="deg")).arcsec
    else:
        cat["sep_arcsec"] = np.nan
    print(
        o.name,
        len(d),
        "crowding transits",
        len(names),
        "mentions",
        len(ids),
        "unique",
        len(cat),
        "identified",
        flush=True,
    )
    return names.merge(cat, on="source_id", how="left", validate="many_to_one")


def photometry(o, cc):
    a = pd.DataFrame(product(o, "PHOTOMETRY"))
    if not a.transit_id.is_unique:
        raise ValueError("Photometry duplicates")
    flags = np.stack(a.phot_ccd_proc_flags.map(numbers)).astype(int)
    info = np.stack(a.xp_ccd_info_flags.map(numbers)).astype(int)
    if flags.shape != (len(a), 12) or info.shape != (len(a), 2):
        raise ValueError("Unexpected flag layout")
    tab = a[["transit_id"]].copy()
    tab["tic"] = o.name
    tab["crowded"] = tab.transit_id.isin(cc.transit_id)
    tab["crowd_expected"] = np.any((flags[:, -2:] & (1 << 12)) != 0, axis=1)
    tab["xp_issue"] = (info != 0).any(axis=1)
    tab["bp_flags"], tab["rp_flags"] = flags[:, -2:].T
    tab["g_n_obs"] = a.g_n_obs.astype(int)
    for band in BANDS:
        col = band + "_obs_time"
        t = pd.to_numeric(a[col], errors="coerce").to_numpy()
        x = np.full(len(a), np.nan)
        use = np.isfinite(t)
        x[use] = btjd(t[use])
        tab[band + "_btjd"] = x
        for f in ("_flux", "_flux_error"):
            tab[band + f] = pd.to_numeric(a[band + f], errors="coerce")
        if band != "g" and np.nanmax(abs(x - tab.g_btjd)) * DAY > 120:
            raise ValueError("Unexpected difference between observation times")
    return tab.sort_values("g_btjd")


def run(download):
    transits, near = [], []
    for tic, o in targets().iterrows():
        d = crowd(o, download)
        near.append(neighbours(o, d, download).assign(tic=tic))
        a = photometry(o, d)
        transits.append(a)
        print("  flags differ", sum(a.crowd_expected != a.crowded), flush=True)
    if not download:
        write_csv(pd.concat(transits, ignore_index=True), DERIVED / "hi-colour-epochs.csv")
        write_csv(pd.concat(near, ignore_index=True), DERIVED / "hi-crowding.csv")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--fetch", action="store_true")
    run(p.parse_args().fetch)
