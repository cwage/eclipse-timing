"""Identify and fetch the 159-source comparison sample without applying an eclipse cut."""

import argparse
import io
import json
import zipfile
from pathlib import Path

import numpy as np
import pandas as pd
from astropy.io import fits

from .core import DERIVED, RAW, table, write_csv
from .fetch import GAIA, get, rows, save
from .spectra import btjd

CACHE = RAW / "cohort"
MAST = "https://mast.stsci.edu/api/v0/"
ARCHIVES = (18342591, 19917941)
IDENT = {"source_id": str, "dr3_source_id": str, "TICID": str}


def select(d):
    criteria = (d.std_dev_rv >= 20) & (d.num_selected_rv >= 12) & (d.std_dev_over_rms_err_rv >= 3)
    return d[criteria].copy()


def seed(location):
    """Portable subset of the earlier TESS peer-search snapshot and the TARS crosswalk."""
    d = pd.read_csv(location / "archival/peers/survey.csv", dtype=IDENT, float_precision="round_trip")
    files = {release: location / f"zenodo/{release}/tars_table_2.csv.zip" for release in ARCHIVES}
    join_parent(d, files, DERIVED)


def join_parent(d, files, folder):
    keep = [
        "source_id",
        "dr3_source_id",
        "phot_g_mean_mag",
        "rotation_period_days",
        "period",
        "ra",
        "dec",
        "std_dev_rv",
        "std_dev_over_rms_err_rv",
        "num_selected_rv",
        "eclipse_flag",
    ]
    if not (
        (d.survey == "TESS")
        & (d.period > 100)
        & (d.rotation_period_days < 1.5)
        & (d.phot_g_mean_mag < 12)
    ).all():
        raise ValueError("Catalogue cuts differ")
    write_csv(d[keep], folder / "cohort-catalogue.csv")
    sample = select(d)
    if sample.source_id.nunique() != 159 or len(sample) != 163:
        raise ValueError("Unrecognized velocity selection")
    ids = set(x.encode() for x in sample.dr3_source_id)
    matches = []
    for release in ARCHIVES:
        with (
            zipfile.ZipFile(files[release]) as z,
            z.open("tars_table_2.csv") as stream,
        ):
            head = next(stream)
            subset = [line for line in stream if line.split(b",", 3)[2] in ids]
        frame = pd.read_csv(
            io.BytesIO(head + b"".join(subset)), dtype=IDENT, float_precision="round_trip"
        )
        print(release, len(frame), frame.dr3_source_id.nunique(), frame.TICID.nunique())
        matches.append(
            frame[["TICID", "dr3_source_id", "adopted_period", "n_secs", "flag_doubled_period"]].assign(
                release=release
            )
        )
    report = pd.concat(matches, ignore_index=True)
    report = report.merge(
        sample[["source_id", "dr3_source_id"]].drop_duplicates(), on="dr3_source_id", validate="m:1"
    )
    write_csv(report, folder / "cohort-crosswalk.csv")


def crosswalk():
    return pd.read_csv(DERIVED / "cohort-crosswalk.csv", dtype=IDENT, float_precision="round_trip")


def metadata():
    ids = sorted(select(table("cohort-catalogue", DERIVED)).source_id.unique())
    query = f"""SELECT source_id,solution_type,parallax,period,period_error,eccentricity,inclination,
        t_periastron,arg_periastron,semi_major_axis,gof,significance
        FROM gaiadr4.nss_two_body_orbit WHERE source_id IN ({",".join(ids)}) ORDER BY source_id,solution_type"""
    path = CACHE / "orbits.csv"
    if not path.exists():
        save(path, rows(query))
    sol = table("orbits", CACHE)
    if not set(sol.source_id) <= set(ids):
        raise ValueError("Unknown orbit")
    write_csv(sol, DERIVED / "cohort-orbits.csv")
    print(sol.groupby("solution_type").size().to_dict())
    mapping = crosswalk()
    tics = sorted(mapping.TICID.unique())
    path = CACHE / "mast.json"
    if not path.exists():
        fil = [
            dict(paramName="provenance_name", values=["TARS"]),
            dict(paramName="target_name", values=tics),
        ]
        query_data = dict(
            service="Mast.Caom.Filtered",
            format="json",
            pagesize=5000,
            page=1,
            params=dict(columns="obsid,target_name,dataURL", filters=fil),
        )
        raw = get(MAST + "invoke", post=True, request=json.dumps(query_data))
        doc = json.loads(raw)
        if doc["status"] != "COMPLETE" or doc["paging"]["pagesFiltered"] > 1 or not doc["data"]:
            raise ValueError("TARS listing incomplete")
        save(path, raw)
    d = pd.DataFrame(json.loads(path.read_text())["data"])
    d = d.rename(columns={"target_name": "tic", "dataURL": "uri"})
    path_cols = d.uri.str.extract(
        r"^mast:HLSP/tars/sec_(\d+)_cam_(\d+)_ccd_(\d+)/hlsp_tars_tess_ffi_s(\d+)-(\d+)_tess_v01_lc.fits$"
    ).astype(int)
    if not (
        (path_cols[0] == path_cols[3]) & (path_cols[4] == d.tic.astype(int)) & d.tic.isin(tics)
    ).all():
        raise ValueError("TARS paths inconsistent")
    d[["sector", "camera", "ccd"]] = path_cols[[0, 1, 2]]
    d = d.sort_values(["tic", "sector", "camera", "ccd", "obsid"])
    if d.uri.duplicated().any():
        raise ValueError("Nonunique product")
    print(len(d), d.tic.nunique(), "duplicate TIC-sector count", d.duplicated(["tic", "sector"]).sum())
    write_csv(d, DERIVED / "cohort-index.csv")


def verify(data, tic, sector):
    with fits.open(io.BytesIO(data)) as h:
        if int(h[0].header["TICID"]) != tic or int(h[0].header["SECTOR"]) != sector:
            raise ValueError("Wrong TARS product")
        t, y = h[1].data["TIME"].astype(float), h[1].data["FLUX"].astype(float)
    good = np.isfinite(t) & np.isfinite(y)
    if len(t[good]) < 2 or np.any(np.diff(t[good]) <= 0):
        raise ValueError(f"Unexpected time axis {tic} S{sector}")
    return np.column_stack([t[good], y[good]])


def extras():
    d = select(table("cohort-catalogue", DERIVED)).drop_duplicates("source_id")
    unmatched = d[~d.source_id.isin(crosswalk().source_id)]
    out = []
    for star in unmatched.itertuples():
        path = CACHE / f"tic-{star.source_id}.json"
        if not path.exists():
            req = dict(
                service="Mast.Catalogs.Tic.Cone",
                params=dict(ra=star.ra, dec=star.dec, radius=0.002),
                format="json",
                pagesize=50,
                page=1,
            )
            save(path, get(MAST + "invoke", post=True, request=json.dumps(req)))
        entries = json.loads(path.read_text())["data"]
        found = [e for e in entries if str(e["GAIA"]) == str(star.dr3_source_id) and e["dstArcSec"] < 1]
        if len(found) != 1:
            raise ValueError("TIC match ambiguous")
        out.append(
            dict(tic=found[0]["ID"], source_id=star.source_id, distance_arcsec=found[0]["dstArcSec"])
        )
    tics = [str(r["tic"]) for r in out]
    path = CACHE / "unmatched.json"
    if not path.exists():
        fil = [
            dict(paramName="provenance_name", values=["TARS"]),
            dict(paramName="target_name", values=tics),
        ]
        req = dict(
            service="Mast.Caom.Filtered",
            format="json",
            pagesize=5000,
            page=1,
            params=dict(columns="obsid,target_name,dataURL", filters=fil),
        )
        save(path, get(MAST + "invoke", post=True, request=json.dumps(req)))
    doc = json.loads(path.read_text())
    if doc["status"] != "COMPLETE" or doc["data"]:
        raise ValueError("Revisit missing products")
    write_csv(pd.DataFrame(out).assign(tars=0), DERIVED / "cohort-unmatched.csv")


def velocities():
    ids = sorted(select(table("cohort-catalogue", DERIVED)).source_id.unique())
    pieces = []
    for j in range(0, len(ids), 32):
        path = CACHE / f"rvs-{j:03}.csv"
        expect = ids[j : j + 32]
        if not path.exists():
            raw = get(
                GAIA,
                ID=",".join(expect),
                RELEASE="Gaia DR4",
                FORMAT="csv",
                RETRIEVAL_TYPE="EPOCH_PARAMETERS_RVS_SINGLE",
                DATA_STRUCTURE="DATAMODEL_GAIA",
            )
            if not raw.startswith(b"solution_id,source_id,transit_id,"):
                raise ValueError(f"Gaia product error {raw[:180]!r}")
            save(path, raw)
        v = pd.read_csv(path, dtype={"source_id": str, "transit_id": str}, float_precision="round_trip")
        if not set(v.source_id) <= set(expect):
            raise ValueError("Wrong Gaia sources")
        pieces.append(v)
    frame = pd.concat(pieces, ignore_index=True).sort_values(["source_id", "obs_time_rv"])
    if frame.duplicated(["source_id", "transit_id"]).any():
        raise ValueError("Duplicate Gaia measurements")
    print(len(frame), "raw visits", frame.source_id.nunique(), "stars")
    use = frame[frame.rv_validity_flag & frame.radial_velocity.notna() & frame.obs_time_rv.notna()]
    out = use[
        [
            "source_id",
            "transit_id",
            "radial_velocity",
            "radial_velocity_error",
            "rv_assumed_sb2",
            "outlier_status",
        ]
    ].copy()
    out["btjd"] = btjd(use.obs_time_rv.to_numpy())
    print(len(out), "valid visits", out.source_id.nunique(), "stars")
    write_csv(out, DERIVED / "cohort-rvs.csv")


def fetch(location=None):
    entries = table("cohort-index", DERIVED)
    for item in entries.itertuples():
        name = Path(item.uri).name
        file = CACHE / str(item.obsid) / name
        if file.exists():
            continue
        if location:
            prior = location / ("tars" if item.tic == 33445288 else "archival/peers/tars") / name
        if (
            location
            and prior.exists()
            and not any(entries.uri.str.endswith(name) & (entries.obsid != item.obsid))
        ):
            raw = prior.read_bytes()
        else:
            # The direct HLSP path avoids transient stalls in the MAST download queue.
            try:
                raw = get("https://archive.stsci.edu/hlsps/" + item.uri.removeprefix("mast:HLSP/"))
            except (OSError, RuntimeError):
                raw = get("https://mast.stsci.edu/api/v0.1/Download/file", uri=item.uri)
        verify(raw, item.tic, item.sector)
        save(file, raw)


def extract():
    series = {}
    for item in table("cohort-index", DERIVED).itertuples():
        path = CACHE / str(item.obsid) / Path(item.uri).name
        series[f"o{item.obsid}"] = verify(path.read_bytes(), item.tic, item.sector)
    print(len(series), "light curves,", sum(map(len, series.values())), "measurements")
    out = DERIVED / "cohort-light.npz"
    if not out.exists():
        with out.open("xb") as stream:
            np.savez_compressed(stream, allow_pickle=False, **series)
    else:
        with np.load(out, allow_pickle=False) as check:
            if set(check.files) != set(series) or any(
                not np.array_equal(check[k], a) for k, a in series.items()
            ):
                raise ValueError("Cohort has changed")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--seed", type=Path)
    p.add_argument("--previous", type=Path)
    p.add_argument("--metadata", action="store_true")
    p.add_argument("--spectroscopy", action="store_true")
    p.add_argument("--fetch", action="store_true")
    p.add_argument("--prepare", action="store_true")
    args = p.parse_args()
    if args.seed:
        seed(args.seed)
    if args.metadata:
        metadata()
    if args.spectroscopy:
        extras()
        velocities()
    if args.fetch:
        fetch(args.previous)
    if args.prepare:
        extract()
