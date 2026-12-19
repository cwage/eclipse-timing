"""Single-exposure WISE photometry around the four original positions."""

import argparse
import io

import numpy as np
import pandas as pd
from astropy.coordinates import SkyCoord, get_body_barycentric
from astropy.time import Time

from .core import BJD0, DAY, DERIVED, C, targets, write_csv
from .fetch import get, save
from .hi_fetch import STORE

API = "https://irsa.ipac.caltech.edu/TAP/sync"
DIRECTORY = STORE / "wise"
CATALOGUES = {"AllWISE": "allwise_p3as_mep", "NEOWISE": "neowiser_p1bs_psd"}


def query(o, survey):
    fields = "ra,dec,mjd,nb,na,cntr,cc_flags,moon_masked,qi_fact,saa_sep"
    if survey == "AllWISE":
        fields += ",source_id_mf,frame_id,cat"
    else:
        fields += ",source_id,scan_id,frame_num,qual_frame,ph_qual,sso_flg,w1sat,w2sat"
    suffix = "_ep" if survey == "AllWISE" else ""
    fields += "," + ",".join(
        "w" + str(band) + key + suffix
        for band in [1, 2]
        for key in ["mpro", "sigmpro", "rchi2", "flux", "sigflux"]
    )
    return (
        f"SELECT TOP 20000 {fields} FROM {CATALOGUES[survey]} WHERE "
        f"CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',{o.ra:.10f},{o.dec:.10f},0.00138888889))=1 "
        "ORDER BY mjd"
    )


def read(buf):
    file = io.BytesIO(buf)
    if b"mjd" not in buf.splitlines()[0]:
        raise ValueError(buf[:160])
    data = pd.read_csv(
        file,
        dtype={
            k: str
            for k in [
                "source_id_mf",
                "source_id",
                "cntr",
                "scan_id",
                "frame_id",
                "cc_flags",
                "moon_masked",
                "ph_qual",
            ]
        },
        float_precision="round_trip",
    )
    if len(data) >= 20000 or data.cntr.duplicated().any() or not data.mjd.is_monotonic_increasing:
        raise ValueError("Ambiguous or truncated WISE data")
    return data


def file(tic, survey):
    return DIRECTORY / f"{tic}-{survey}.csv"


def fetch():
    for tic, o in targets().iterrows():
        for survey in CATALOGUES:
            name = file(tic, survey)
            if not name.exists():
                raw = get(
                    API, post=True, REQUEST="doQuery", LANG="ADQL", FORMAT="csv", QUERY=query(o, survey)
                )
                read(raw)
                save(name, raw)
            frame = read(name.read_bytes())
            print(tic, survey, len(frame), frame.mjd.min(), frame.mjd.max(), flush=True)


def btjd(mjd, star, survey):
    # Treat the frame midpoints as UTC. NEOWISE W1 and W2 use the published timing offset.
    seconds = np.where(mjd < 57196.47882488, 1.57, 0.57) if survey == "NEOWISE" else np.zeros(len(mjd))
    t = Time(mjd - seconds / DAY, format="mjd", scale="utc")
    earth = get_body_barycentric("earth", t).xyz.to_value("km")
    return t.tdb.jd - BJD0 + (star.cartesian.xyz.value @ earth) / (C * DAY)


def prepare(tic, o, survey):
    raw = read(file(tic, survey).read_bytes())
    star = SkyCoord(o.ra, o.dec, unit="deg")
    pos = SkyCoord(raw.ra, raw.dec, unit="deg")
    raw["separation_as"] = pos.separation(star).arcsec
    if len(raw) == 0 or raw.separation_as.min() > 2:
        raise ValueError(f"No counterpart for {tic}")
    if survey == "AllWISE":
        raw["key"] = raw.frame_id
    else:
        raw["key"] = raw.scan_id + "-" + raw.frame_num.astype(str)
    d = raw[raw.separation_as <= 2].sort_values(["separation_as", "cntr"]).drop_duplicates("key")
    d = d.sort_values("mjd").reset_index(drop=True)
    if d.key.isna().any() or (np.diff(d.mjd) < 1e-7).any():
        raise ValueError(f"Duplicate WISE times {survey}")
    d["btjd"] = btjd(d.mjd.to_numpy(), star, survey)
    out = []
    for j in [1, 2]:
        b = "w" + str(j)
        suf = "_ep" if survey == "AllWISE" else ""
        frame = d.qual_frame if survey == "NEOWISE" else pd.Series(10, index=d.index)
        sat = d[b + "sat"] if survey == "NEOWISE" else pd.Series(np.nan, index=d.index)
        mag = d[b + "mpro" + suf]
        err = d[b + "sigmpro" + suf]
        mask = d.cc_flags.str[j - 1].fillna("?")
        moon = d.moon_masked.str[j - 1].fillna("?")
        usable = (
            np.isfinite(mag) & (err > 0) & (err < 0.1) & (frame > 0) & (d.qi_fact > 0) & (d.saa_sep > 0)
        )
        baseline = usable & (mask == "0") & (moon == "0") & (d.qi_fact == 1)
        unsat = baseline & sat.eq(0)
        dat = dict(
            tic=tic,
            survey=survey,
            band=b,
            exposure=d.key,
            cntr=d.cntr,
            separation_as=d.separation_as,
            mjd=d.mjd,
            btjd=d.btjd,
            magnitude=mag,
            mag_error=err,
            nb=d.nb,
            fit_chi=d[b + "rchi2" + suf],
            saturation=sat,
            flag=mask,
            moon=moon,
            qual_frame=frame if survey == "NEOWISE" else np.nan,
            qi_fact=d.qi_fact,
            saa_deg=d.saa_sep,
            relaxed=usable,
            standard=baseline,
            unsaturated=unsat,
        )
        out.append(pd.DataFrame(dat))
    return pd.concat(out, ignore_index=True)


def archive():
    rows = []
    meta = []
    for tic, o in targets().iterrows():
        for survey in CATALOGUES:
            d = prepare(tic, o, survey)
            raw = read(file(tic, survey).read_bytes())
            for b, g in d.groupby("band"):
                sample = g[g.standard]
                meta.append(
                    dict(
                        tic=tic,
                        survey=survey,
                        band=b,
                        cone=len(raw),
                        matched=len(g),
                        relaxed=g.relaxed.sum(),
                        standard=len(sample),
                        unsaturated=g.unsaturated.sum(),
                        distance_as=g.separation_as.median(),
                        magnitude=g.magnitude.median(),
                        error_mag=g.mag_error.median(),
                        first=g.btjd.min(),
                        last=g.btjd.max(),
                    )
                )
            rows.append(d)
    all_obs = pd.concat(rows, ignore_index=True)
    report = pd.DataFrame(meta)
    print(report.round(3).to_string(index=False))
    write_csv(all_obs, DERIVED / "hi-wise.csv")
    write_csv(report, DERIVED / "hi-wise-coverage.csv")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--fetch", action="store_true")
    if p.parse_args().fetch:
        fetch()
    else:
        archive()
