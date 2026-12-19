"""Gaia DR3 sampled XP spectra, 2MASS fluxes and line-of-sight dust for the other fields."""

import argparse
import io
from functools import partial

import numpy as np
import pandas as pd
from astropy.coordinates import SkyCoord

from .core import DERIVED, table, targets, write_csv
from .fetch import GAIA, TAP
from .hi_sed_data import API, DUST, MASS, SVO, dr3, dust, read, response, xp

MASS_IDS = {360951739: "12462770-7642259", 289095474: "01333901+7555586", 135422623: "12281484-4139329"}


def infrared(blob, tic):
    q = pd.read_csv(io.BytesIO(blob), dtype={"cc_flg": str, "rd_flg": str})
    if (
        len(q) != 1
        or q.designation.item() != MASS_IDS[tic]
        or q.cc_flg.item() != "000"
        or q.ph_qual.item() != "AAA"
    ):
        raise ValueError(f"Uncertain infrared match {tic}")
    return q


def run(download):
    name = "GAIA/GAIA3.G"
    passband = read("G", "xml", download, partial(response, name=name), SVO, ID=name)
    colours = []
    for band in ("bp", "rp"):
        curve = read(
            "G" + band, "xml", download, partial(response, name=name + band), SVO, ID=name + band
        )
        colours.append(curve.assign(band=band))
    samples = []
    records = []
    for tic, star in targets().iterrows():
        if tic not in MASS_IDS:
            source = table("hi-sed-source", DERIVED)
            flux = table("hi-sed-xp", DERIVED)
            mass = table("hi-sed-infrared", DERIVED)
            if len(str(mass.cc_flg.iloc[0])) != 3 and mass.cc_flg.item() == 0:
                mass["cc_flg"] = "000"
        else:
            ra, dec = star.ra, star.dec
            sql = (
                "SELECT source_id,ra,dec,parallax,parallax_error,ruwe,phot_g_mean_mag,phot_bp_mean_mag,phot_rp_mean_mag,bp_rp,has_xp_sampled FROM gaiadr3.gaia_source WHERE source_id = "
                + star.source_id
            )
            source = read(
                f"source-{tic}",
                "csv",
                download,
                partial(dr3, source=star.source_id),
                TAP,
                REQUEST="doQuery",
                LANG="ADQL",
                FORMAT="csv",
                QUERY=sql,
            )
            flux = read(
                f"gaia-{tic}",
                "csv",
                download,
                partial(xp, source=star.source_id),
                GAIA,
                RETRIEVAL_TYPE="XP_SAMPLED",
                ID=star.source_id,
                FORMAT="CSV",
                DATA_STRUCTURE="DATAMODEL_GAIA",
                RELEASE="Gaia DR3",
            )
            ebv = read(f"dust-{tic}", "xml", download, dust, DUST, locstr=f"{ra} {dec} equ j2000")
            msql = MASS.split("CIRCLE(")[0] + f"CIRCLE('ICRS',{ra},{dec},0.002))=1"
            mass = read(
                f"2mass-{tic}",
                "csv",
                download,
                partial(infrared, tic=tic),
                API,
                REQUEST="doQuery",
                LANG="ADQL",
                FORMAT="csv",
                QUERY=msql,
            ).assign(ebv_map=ebv)
        if source.source_id.item() != star.source_id or not np.isfinite(flux.flux).all():
            raise ValueError("XP source or sample error")
        target = SkyCoord(star.ra, star.dec, unit="deg")
        reference = SkyCoord(source.ra.item(), source.dec.item(), unit="deg")
        ir = SkyCoord(mass.ra.item(), mass.dec.item(), unit="deg")
        if reference.separation(target).arcsec > 1 or ir.separation(target).arcsec > 2:
            raise ValueError("Unexpected position")
        print(
            tic, star.source_id, round(ir.separation(target).arcsec, 2), mass.ebv_map.item(), flush=True
        )
        samples.append(flux.assign(tic=tic))
        records.append(
            pd.concat([source.add_prefix("dr3_"), mass], axis=1).assign(
                tic=tic,
                parallax=star.parallax,
                sep_dr3_as=target.separation(reference).arcsec,
                sep_2mass_as=target.separation(ir).arcsec,
            )
        )
    if not download:
        write_csv(passband, DERIVED / "hi-g-band.csv")
        write_csv(pd.concat(colours, ignore_index=True), DERIVED / "hi-bprp-band.csv")
        write_csv(pd.concat(samples, ignore_index=True), DERIVED / "hi-colour-xp.csv")
        write_csv(pd.concat(records, ignore_index=True), DERIVED / "hi-colour-sources.csv")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--fetch", action="store_true")
    run(p.parse_args().fetch)
