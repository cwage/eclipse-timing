"""Retain small public cone and rectangular query responses for all four fields."""

import argparse
import io
from xml.etree import ElementTree

import numpy as np
import pandas as pd
from astropy.coordinates import SkyCoord

from .core import DERIVED, targets, write_csv
from .fetch import get, save
from .hi_mrs import ARCHIVE, FIELDS
from .hi_other import OLDER
from .spectra import product

ESO = "https://archive.eso.org/tap_obs/sync"
GAVO = "https://dc.g-vo.org/tap/sync"
GALAH = "https://datacentral.org.au/vo/tap/sync"
NORTH = 289095474
OBS = 783810003


def tap(data, sql, survey):
    label = OLDER / f"survey-{survey}.csv"
    if not label.is_file():
        if not data:
            raise FileNotFoundError(label)
        raw = get(
            {"raw": ESO, "galah": GALAH, "gavo": GAVO, "eso": ESO}[survey],
            REQUEST="doQuery",
            LANG="ADQL",
            FORMAT="csv",
            QUERY=sql,
        )
        validate(raw)
        save(label, raw)
    return validate(label.read_bytes())


def validate(raw):
    d = pd.read_csv(io.BytesIO(raw))
    d.columns = d.columns.str.lower()
    if "s_ra" in d:
        d = d.rename(columns={"s_ra": "ra", "s_dec": "dec"})
    if len(d) >= 100 or not {"ra", "dec"} <= set(d.columns):
        raise ValueError("TAP response missing positions or truncated")
    return d


def boxes(stars, a, d):
    return " OR ".join(
        f"({a} between {r.ra - 0.06:.6f} and {r.ra + 0.06:.6f} and {d} between {r.dec - 0.012:.6f} and {r.dec + 0.012:.6f})"
        for r in stars.itertuples()
    )


def surveys(stars):
    sql = "SELECT TOP 100 obs_id, s_ra,s_dec,t_min,t_max, instrument_name,dataproduct_type,target_name FROM ivoa.ObsCore WHERE "
    yield "eso", sql + boxes(stars, "s_ra", "s_dec")
    yield (
        "raw",
        "SELECT TOP 100 dp_id,ra,dec,dp_type,dp_tech,instrument,mjd_obs,target FROM dbo.raw WHERE dp_cat='SCIENCE' AND ("
        + boxes(stars, "ra", "dec")
        + ")",
    )
    yield (
        "galah",
        "SELECT TOP 100 sobject_id,gaiadr3_source_id,survey_name,field_id,mjd,ra,dec,flag_sp,flag_red FROM galah_dr4.mainspectable WHERE "
        + boxes(stars, "ra", "dec"),
    )
    q = " OR ".join(
        [
            f"1=CONTAINS(POINT('ICRS',s_ra,s_dec),CIRCLE('ICRS',{r.ra},{r.dec},0.01))"
            for r in stars.itertuples()
        ]
    )
    yield (
        "gavo",
        "SELECT TOP 100 obs_collection,instrument_name,target_name,s_ra,s_dec,t_min,t_max,em_res_power,access_format,obs_id FROM ivoa.ObsCore WHERE dataproduct_type='spectrum' AND ("
        + q
        + ")",
    )


def read_cone(raw, keep):
    root = ElementTree.fromstring(raw)
    if any(
        k.attrib.get("value") in ("ERROR", "OVERFLOW") for k in root.findall(".//{*}INFO")
    ) or not root.findall(".//{*}TABLE"):
        raise ValueError("Incomplete LAMOST response")
    names = [n.attrib["name"] for n in root.findall(".//{*}FIELD")]
    if not {"obsid", "ra", "dec"} <= set(names):
        raise ValueError("LAMOST positions unavailable")
    return pd.DataFrame(
        [
            {k: v.text for k, v in zip(names, r.findall("{*}TD"), strict=True) if k in keep}
            for r in root.findall(".//{*}TR")
        ],
        columns=keep,
    )


def cone(tic, med=True, download=False, keep=FIELDS):
    o = targets().loc[tic]
    label = "med" if med else ""
    path = OLDER / f"dr12-{label}cone-{tic}.xml"
    if not path.exists() and download:
        raw = get(ARCHIVE + label + "voservice/conesearch", RA=str(o.ra), DEC=str(o.dec), SR="0.006")
        read_cone(raw, keep)
        save(path, raw)
    return read_cone(path.read_bytes(), keep)


def summarize(tic, o, name, g):
    if len(g):
        sep = (
            SkyCoord(g.ra.to_numpy(float), g.dec.to_numpy(float), unit="deg")
            .separation(SkyCoord(o.ra, o.dec, unit="deg"))
            .arcsec
        )
    else:
        sep = np.array([])
    ok = sep <= 10
    label = "obsid" if "obsid" in g else "obs_id" if "obs_id" in g else None
    ids = " ".join(sorted(set(g.loc[ok, label].astype(str)))) if label else ""
    return dict(
        tic=tic,
        survey=name,
        rows_36as=sum(sep <= 36),
        rows_10as=ok.sum(),
        nearest_as=min(sep) if any(sep <= 36) else np.nan,
        ids=ids,
    )


def run(download=False):
    stars = targets()
    rows = []
    stats = []
    for tic, o in stars.iterrows():
        for med, label in [(True, "mrs"), (False, "lrs")]:
            g = cone(tic, med, download)
            item = summarize(tic, o, label, g)
            print(item, flush=True)
            rows.append(item)
        if not download:
            rv = product(o, "PARAMETERS_RVS_SINGLE")
            spec = product(o, "SPECTRUM_RVS")
            good = {
                r["transit_id"] for r in rv if r["rv_validity_flag"] == "true" and r["radial_velocity"]
            }
            no = [r for r in spec if r["is_contaminated"] == "false"]
            used = [r for r in no if r["transit_id"] in good]
            stats.append(
                dict(tic=tic, parameters=len(rv), spectra=len(spec), clean=len(no), used=len(used))
            )
    for name, sql in surveys(stars):
        d = tap(download, sql, name)
        print(name, len(d), flush=True)
        for tic, o in stars.iterrows():
            rows.append(summarize(tic, o, name, d))
    if not download:
        write_csv(pd.DataFrame(rows), DERIVED / "hi-archive-matches.csv")
        write_csv(pd.DataFrame(stats), DERIVED / "hi-gaia-coverage.csv")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--fetch", action="store_true")
    run(p.parse_args().fetch)
