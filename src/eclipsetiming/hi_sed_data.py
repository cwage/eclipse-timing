"""Fetch catalogued fluxes, bandpasses and additional stellar models for TIC 350100733."""

import argparse
import io
from xml.etree import ElementTree

import numpy as np
import pandas as pd

from .core import DERIVED, write_csv
from .fetch import GAIA, TAP, get, save
from .hi_fetch import DEC, RA, SOURCE
from .hi_mrs_models import ROOT, VERSION, validate
from .hi_other import OLDER
from .hi_wise import API
from .spectra import numbers

DUST = "https://irsa.ipac.caltech.edu/cgi-bin/DUST/nph-dust"
SVO = "https://svo2.cab.inta-csic.es/theory/fps/fps.php"
FILTERS = {
    "J": "2MASS/2MASS.J",
    "H": "2MASS/2MASS.H",
    "Ks": "2MASS/2MASS.Ks",
    "TESS": "TESS/TESS.Red",
    "K2": "Kepler/Kepler.K",
}
MASS = (
    "SELECT TOP 5 ra,dec,designation,j_m,j_msigcom,h_m,h_msigcom,k_m,k_msigcom,ph_qual,rd_flg,cc_flg,jdate FROM fp_psc WHERE CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',"
    + str(RA)
    + ","
    + str(DEC)
    + ",0.002))=1"
)
EXTRA = [4800, 5000, 5200, 5400, 5500, 5600, 5800]


def resources():
    for z in (0.0, 0.5):
        label = "-0.0" if z == 0.0 else "%2B0.5"
        for t in EXTRA:
            name = f"lte{t:05d}-4.00{label}.{VERSION}-HiRes.fits"
            yield f"t{t}g40z{int(z * 10)}", f"{VERSION}/Z{label}/{name}", (t, 4.0, z)


def xp(data, source=SOURCE):
    info = pd.read_csv(io.BytesIO(data), dtype={"source_id": str})
    if len(info) != 1 or info.source_id.item() != source:
        raise ValueError("Unexpected DR3 position")
    flux = numbers(info.flux.item())
    err = numbers(info.flux_error.item())
    if len(flux) != 343 or not np.all(flux > 0) or not np.all(err > 0):
        raise ValueError("Unexpected DR3 spectrophotometry")
    return pd.DataFrame(dict(wave_nm=np.arange(336, 1021, 2), flux=flux, error=err))


def twomass(data):
    info = pd.read_csv(io.BytesIO(data), dtype={"cc_flg": str, "rd_flg": str})
    if (
        len(info) != 1
        or info.designation.item() != "10251635+1106053"
        or info.ph_qual.item() != "AAA"
        or info.cc_flg.item() != "000"
    ):
        raise ValueError("Unexpected 2MASS field")
    return info


def dust(data):
    root = ElementTree.fromstring(data)
    if root.attrib["status"] != "ok":
        raise ValueError("No dust-map result")
    return float((root.findtext(".//refPixelValueSandF") or "").split()[0])


def response(data, name):
    tree = ElementTree.fromstring(data)
    meta = {e.attrib["name"]: e.attrib.get("value") for e in tree.findall(".//{*}PARAM")}
    if meta.get("filterID") != name:
        raise ValueError("Filter mismatch")
    fields = tree.findall(".//{*}FIELD")
    if fields[0].attrib["unit"].lower() != "angstrom" or len(fields) != 2:
        raise ValueError("Bandpass unit changed")
    tab = np.array([[float(x.text or "") for x in r.findall("{*}TD")] for r in tree.findall(".//{*}TR")])
    if not np.all(np.diff(tab[:, 0]) > 0) or len(tab) < 25:
        raise ValueError("Invalid bandpass range")
    return pd.DataFrame(
        dict(wave_nm=tab[:, 0] / 10, response=tab[:, 1], detector=int(meta["DetectorType"] or ""))
    )


def read(label, ext, do_fetch, func, url, **params):
    path = OLDER / f"sed-{label}.{ext}"
    if do_fetch and not path.exists():
        blob = get(url, **params)
        func(blob)
        save(path, blob)
    return func(path.read_bytes())


def dr3(blob, source=SOURCE):
    a = pd.read_csv(io.BytesIO(blob), dtype={"source_id": str})
    if len(a) != 1 or a.source_id.item() != source:
        raise ValueError("Unexpected DR3 source")
    return a


def products(do_fetch):
    source = read(
        "source",
        "csv",
        do_fetch,
        dr3,
        TAP,
        REQUEST="doQuery",
        LANG="ADQL",
        FORMAT="csv",
        QUERY=f"SELECT source_id,ra,dec,parallax,parallax_error,ruwe,phot_g_mean_mag,phot_bp_mean_mag,phot_rp_mean_mag,bp_rp,has_xp_sampled FROM gaiadr3.gaia_source WHERE source_id = {SOURCE}",
    )
    star = read(
        "gaia",
        "csv",
        do_fetch,
        xp,
        GAIA,
        RETRIEVAL_TYPE="XP_SAMPLED",
        ID=SOURCE,
        FORMAT="CSV",
        DATA_STRUCTURE="DATAMODEL_GAIA",
        RELEASE="Gaia DR3",
    )
    ebv = read("dust", "xml", do_fetch, dust, DUST, locstr=f"{RA} {DEC} equ j2000")
    mass = read(
        "2mass", "csv", do_fetch, twomass, API, REQUEST="doQuery", LANG="ADQL", FORMAT="csv", QUERY=MASS
    )
    bands = []
    for key, name in FILTERS.items():
        curve = read(key, "xml", do_fetch, lambda data, k=name: response(data, k), SVO, ID=name)
        bands.append(curve.assign(band=key))
    if do_fetch:
        for key, path, pars in resources():
            dest = OLDER / f"phx-{key}.fits"
            if not dest.exists():
                blob = get(ROOT + path)
                validate(blob, pars)
                save(dest, blob)
    else:
        write_csv(source, DERIVED / "hi-sed-source.csv")
        write_csv(star, DERIVED / "hi-sed-xp.csv")
        write_csv(mass.assign(ebv_map=ebv), DERIVED / "hi-sed-infrared.csv")
        write_csv(pd.concat(bands, ignore_index=True), DERIVED / "hi-sed-response.csv")
        print("XP", len(star), "Dust", ebv, "2MASS", mass.designation.item())


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--fetch", action="store_true")
    products(p.parse_args().fetch)
