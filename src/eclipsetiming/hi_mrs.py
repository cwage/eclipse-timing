"""Fetch public LAMOST DR12 exposures, isolate timing information and predict velocities."""

import argparse
import gzip
import io
from pathlib import Path
from xml.etree import ElementTree

import numpy as np
import pandas as pd
from astropy.io import fits
from astropy.time import Time

from .core import DAY, DERIVED, RESULTS, table, targets, write_csv
from .fetch import get, save
from .hi_fetch import DEC, RA, SOURCE, TIC
from .hi_history import models, parameters
from .hi_lamost import epoch
from .hi_other import OLDER
from .orbit import orbit

ARCHIVE = "https://www.lamost.org/dr12/v2.0/"
FIELDS = "obsid obsdate mjd lmjd lmjm planid spid fiberid band ra dec ra_obs dec_obs snr gaia_source_id fibertype offsets offsets_v coadd fibermask bad_b bad_r spec".split()
VISITS = (1114301219, 1163011173, 1166511173, 1196211173, 1233611173)


def catalog(med=True, download=False, keep=FIELDS):
    label = "med" if med else ""
    path = OLDER / f"dr12-{label}cone-{TIC}.xml"
    if not path.exists() and download:
        raw = get(ARCHIVE + label + "voservice/conesearch", RA=str(RA), DEC=str(DEC), SR="0.006")
        if not ElementTree.fromstring(raw).findall(".//{*}TR"):
            raise ValueError("Empty catalogue response")
        save(path, raw)
    root = ElementTree.fromstring(path.read_bytes())
    names = [n.attrib["name"] for n in root.findall(".//{*}FIELD")]
    if any(k.attrib.get("value") in ("ERROR", "OVERFLOW") for k in root.findall(".//{*}INFO")):
        raise ValueError("Unexpected LAMOST cone status")
    vectors = [
        {k: v.text for k, v in zip(names, r.findall("{*}TD"), strict=True) if k in keep}
        for r in root.findall(".//{*}TR")
    ]
    df = pd.DataFrame(vectors)
    if med and (
        len(df) != 38
        or set(df.obsid.astype(int)) != set(VISITS)
        or not df.gaia_source_id.eq(SOURCE).all()
    ):
        raise ValueError("Unexpected DR12 targets")
    if not med and df.obsid.to_list() != ["618308086"]:
        raise ValueError("Changed low-resolution archive")
    return df


def path_of(n):
    return OLDER / f"dr12-mrs-{n}.fits.gz"


def headers(n, raw):
    data = gzip.decompress(raw) if raw.startswith(b"\x1f\x8b") else raw
    if not data.startswith(b"SIMPLE") or len(data) % 2880:
        raise ValueError(("Invalid LAMOST FITS file", len(raw), raw[:60]))
    with fits.open(io.BytesIO(data), do_not_scale_image_data=True) as hd:
        head = [h.header.copy() for h in hd]
        if int(head[0]["OBSID"]) != n or len(head) < 4:
            raise ValueError("Observation mismatch")
        for unit in hd:
            if unit.header["NAXIS"] > 0 and not isinstance(unit, fits.BinTableHDU):
                raise ValueError("Unexpected image in archive")
            info = unit.fileinfo()
            end = info["datLoc"] + info["datSpan"]
        if end != len(data):
            raise ValueError("Incomplete spectrum")
    return head


def fetch():
    catalog(False, True)
    cat = catalog(download=True)
    print("Catalogue exposure rows", len(cat))
    for n in VISITS:
        dest = path_of(n)
        if not dest.is_file():
            data = get(ARCHIVE + f"medspectrum/fits/{n}")
            headers(n, data)
            save(dest, data)
        h = headers(n, dest.read_bytes())
        print(n, h[0].get("DATE-OBS"), len(h), [(z["NAXIS1"], z["NAXIS2"]) for z in h[1:]], flush=True)


def stamp(lmjm, seconds):
    return Time((lmjm - 480 + seconds / 120) / 1440, scale="utc", format="mjd")


def arm(header, key, mid):
    a, b = Time(header["DATE-BEG"]), Time(header["DATE-END"])
    if abs((b - a).sec - header["EXPTIME"]) > 0.1:
        raise ValueError("LAMOST duration mismatch")
    obs = Time(header["DATE-OBS"])
    avg = Time(0.5 * (a.mjd + b.mjd) - 8 / 24, format="mjd", scale="utc")
    if abs((obs - avg).sec) > 61:
        raise ValueError("Unexpected DATE-OBS convention")
    return {key + "_obs": obs.isot, key + "_utc": avg.isot, key + "_dt_sec": (avg - mid).sec}


def timings():
    cat = catalog()
    records = []
    for n in VISITS:
        h = headers(n, path_of(n).read_bytes())
        if not h[0]["HELIO"] or not h[0]["VACUUM"]:
            raise ValueError("Unexpected LAMOST frame")
        hdus = {x["EXTNAME"]: x for x in h[3:]}
        data = cat[cat.obsid.eq(str(n)) & cat.coadd.eq("0")]
        if len(hdus) != len(data):
            raise ValueError("Unmatched exposures")
        for k, group in data.groupby("lmjm"):
            b, r = [hdus[f"{label}-{k}"] for label in "BR"]
            if not int(b["LMJM"]) == int(r["LMJM"]) == int(k) or b["EXPTIME"] != r["EXPTIME"]:
                raise ValueError("Unexpected arm pairing")
            seconds = b["EXPTIME"]
            mid = stamp(int(k), seconds)
            row = group.iloc[0]
            for key in ("bad_b", "bad_r", "spid", "fiberid"):
                if group[key].nunique() != 1:
                    raise ValueError(("Inconsistent flags", n, k, key))
            sb, sr = [float(group.loc[group.band == label, "snr"].item()) for label in "BR"]
            records.append(
                dict(
                    obsid=n,
                    lmjm=int(k),
                    plate=row.planid,
                    spid=row.spid,
                    fibre=row.fiberid,
                    utc=mid.isot,
                    seconds=seconds,
                    snr_b=sb,
                    snr_r=sr,
                    signal=min(sb, sr) >= 10,
                    mask=int(group.fibermask.iloc[0]) | int(group.fibermask.iloc[1]),
                    mask_b=group.loc[group.band == "B", "fibermask"].item(),
                    mask_r=group.loc[group.band == "R", "fibermask"].item(),
                    visit_mask=h[0]["FIB_MASK"],
                    bad_b=row.bad_b,
                    bad_r=row.bad_r,
                    **arm(b, "b", mid),
                    **arm(r, "r", mid),
                )
            )
    return pd.DataFrame(records)


def forecast(o, times):
    clocks = models(o)
    par, _ = parameters(o, clocks)
    records = []
    for row in times.itertuples():
        for source, when in (("lmjm", row.utc), ("blue", row.b_utc), ("red", row.r_utc)):
            btjd, sun = epoch(o, when)
            u = btjd + np.linspace(-0.5, 0.5, 81) * row.seconds / DAY
            _, v = orbit(o, u)
            for fit in par.itertuples():
                c = clocks[fit.model]
                phase = c.advance(o, u) % 1
                y = fit.gaia_gamma - fit.gaia_amplitude * np.sin(2 * np.pi * phase) + c.k * v
                records.append(
                    dict(
                        obsid=row.obsid,
                        lmjm=row.lmjm,
                        midpoint=source,
                        utc=when,
                        btjd=btjd,
                        model=fit.model,
                        signal=row.signal,
                        mask=row.mask,
                        phase=phase[40],
                        solar_kms=sun,
                        velocity_kms=y[40],
                        bary_mean_kms=np.mean(y[1::2]),
                        helio_mean_kms=np.mean(y[1::2]) - sun,
                        range_kms=np.ptp(y),
                        swing_kms=y[-1] - y[0],
                        fit_rms_kms=fit.gaia_rms,
                    )
                )
    return pd.DataFrame(records)


def run(out):
    pred = forecast(targets().loc[TIC], table("hi-mrs-times", DERIVED))
    write_csv(pred, out / "hi-mrs-predictions.csv")
    sel = pred[pred.model.isin(["pipeline", "linear"]) & pred.signal]
    print(sel.pivot(index="lmjm", columns=["model", "midpoint"], values="helio_mean_kms").round(2))
    print(
        sel.query('model=="pipeline" and midpoint=="lmjm"')[["lmjm", "utc", "phase", "range_kms"]].round(
            3
        )
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--fetch", action="store_true")
    parser.add_argument("--prepare", action="store_true")
    parser.add_argument("--out", type=Path, default=RESULTS)
    args = parser.parse_args()
    if args.fetch:
        fetch()
    elif args.prepare:
        write_csv(timings(), DERIVED / "hi-mrs-times.csv")
    else:
        run(args.out)
