"""Keep the independent K2 camera controls and detector information around cadence 146705."""

import argparse
import io

import numpy as np
import pandas as pd
from astropy.coordinates import SkyCoord
from astropy.io import fits
from astropy.time import Time

from .core import DAY, DERIVED, table, targets, write_csv
from .fetch import JPL, get, save
from .hi_archive import save_arrays
from .hi_fetch import STORE, TIC
from .hi_k2 import BUCKET, CADENCE, EPIC, FILES, ZERO, read

TAP = "https://exoplanetarchive.ipac.caltech.edu/TAP/sync"
NEAR = """select epic_number,ra,dec,k2_kepmag,k2_campaign_str,k2_lcflag from k2targets where k2_campaign_str='14' and k2_lcflag=1 and ra between 156.028 and 156.609 and dec between 10.811 and 11.392 order by epic_number"""
PEAK = 146705
DIRECTORY = STORE / "controls"


def ephemeris(download=False):
    file = STORE / "kepler-2017-vectors.txt"
    if not file.exists() and download:
        data = get(
            JPL,
            format="text",
            COMMAND="'-227'",
            CENTER="'500@0'",
            EPHEM_TYPE="VECTORS",
            VEC_TABLE="1",
            REF_PLANE="FRAME",
            OUT_UNITS="KM-S",
            CSV_FORMAT="YES",
            START_TIME="'2017-05-29'",
            STOP_TIME="'2017-08-23'",
            STEP_SIZE="'6 h'",
        )
        if b"$$SOE" not in data or b"Kepler" not in data or b"$$EOE" not in data:
            raise ValueError(data[:500])
        save(file, data)
    return file.read_text()


def vectors():
    buf = ephemeris()
    if (
        "Target body name: Kepler (spacecraft) (-227)" not in buf
        or "Solar System Barycenter (0)" not in buf
    ):
        raise ValueError("Wrong reference frame")
    lines = buf.split("$$SOE")[1].split("$$EOE")[0].strip().splitlines()
    v = np.array([[float(r.split(",")[k]) for k in (0, 2, 3, 4)] for r in lines])
    if not np.allclose(np.diff(v[:, 0]), 0.25):
        raise ValueError("Changed Horizons cadence")
    write_csv(pd.DataFrame(v, columns=["jd_tdb", "x_km", "y_km", "z_km"]), DERIVED / "hi-k2-vectors.csv")


def selection():
    o = targets().loc[TIC]
    s = table("k2-controls", STORE)
    if s.epic_number.duplicated().any() or not s.k2_campaign_str.eq(14).all():
        raise ValueError("Unexpected K2 target table")
    s["arcmin"] = SkyCoord(o.ra, o.dec, unit="deg").separation(SkyCoord(s.ra, s.dec, unit="deg")).arcmin
    s = s.sort_values("arcmin")
    if s.epic_number.iloc[0] != EPIC or s.arcmin.iloc[0] > 0.04:
        raise ValueError("Mismatched field")
    s = s[s.epic_number != EPIC].copy()
    bright = s[s.k2_kepmag.between(9, 14.5)].head(16)
    return pd.concat([s.head(4), bright]).drop_duplicates("epic_number")


def filename(n):
    return f"ktwo{n}-c14_llc.fits"


def url(n):
    return f"{BUCKET}/lightcurves/c14/{n // 100000 * 100000:09d}/{n % 100000 // 1000 * 1000:05d}/{filename(n)}"


def validate(raw, n):
    with fits.open(io.BytesIO(raw), do_not_scale_image_data=True) as h:
        if max(h[2].header["NAXIS1"], h[2].header["NAXIS2"]) > 1000:
            raise ValueError("Unexpected aperture dimensions")
        z = h[0].header
        if z["KEPLERID"] != n or z["CAMPAIGN"] != 14 or z["OBSMODE"] != "long cadence":
            raise ValueError("Wrong K2 record")
        for unit in h:
            info = unit.fileinfo()
            end = info["datLoc"] + info["datSpan"]
            block = raw[info["hdrLoc"] : end]
            total = int(np.frombuffer(block, dtype=">u4").sum(dtype=np.uint64))
            if "CHECKSUM" not in unit.header or not total or total % 0xFFFFFFFF:
                raise ValueError(f"K2 control checksum error {n}")
        if end != len(raw):
            raise ValueError("Truncated K2 file")


def fetch():
    ephemeris(download=True)
    field = STORE / "k2-controls.csv"
    if not field.is_file():
        raw = get(TAP, query=NEAR, format="csv")
        if not raw.startswith(b"epic_number") or b"248817572" not in raw:
            raise ValueError("Unexpected K2 target response")
        save(field, raw)
    for n in selection().epic_number:
        f = DIRECTORY / filename(n)
        if not f.is_file():
            data = get(url(n))
            validate(data, n)
            save(f, data)


def controls():
    parts = []
    for r in selection().itertuples():
        f = DIRECTORY / filename(r.epic_number)
        validate(f.read_bytes(), r.epic_number)
        with fits.open(f) as h:
            hdr = h[0].header
            t = h[1].data
            inside = abs(t["CADENCENO"] - PEAK) <= 42
            if (t["CADENCENO"] == PEAK).sum() != 1:
                raise ValueError("Missing contemporaneous exposure")
            part = pd.DataFrame(
                dict(
                    epic=r.epic_number,
                    arcmin=r.arcmin,
                    mag=r.k2_kepmag,
                    channel=hdr["CHANNEL"],
                    cadence=t["CADENCENO"][inside].astype(int),
                    quality=t["SAP_QUALITY"][inside].astype(int),
                    flux=t["SAP_FLUX"][inside].astype(float),
                    error=t["SAP_FLUX_ERR"][inside].astype(float),
                    background=t["SAP_BKG"][inside].astype(float),
                )
            )
            parts.append(part)
    return pd.concat(parts, ignore_index=True)


def extras():
    data = read()
    with fits.open(STORE / FILES["target_pixel_files"]) as h:
        if (h[2].header["NAXIS1"], h[2].header["NAXIS2"]) != (13, 13):
            raise ValueError("Unexpected K2 target pixel shape")
        d = h[1].data
        use = np.isin(d["CADENCENO"], data["cadenceno"])
        if not np.array_equal(d["CADENCENO"][use], data["cadenceno"]):
            raise ValueError("Changed order")
        raw = d["RAW_CNTS"][use].astype("<i4")
        bg = d["FLUX_BKG"][use].astype("<f4")
        cosmic = d["COSMIC_RAYS"][use].astype("<f4")
        roll = d["RB_LEVEL"][use].astype("<f4")
        x = d["TIME"][use].astype(float)
        corr = d["TIMECORR"][use].astype(float)
        peak = np.flatnonzero(d["CADENCENO"][use] == PEAK).item()
        if d["QUALITY"][use][peak] != 0 or np.argmax(data["flux"]) != peak:
            raise ValueError("Failed to identify the original bright exposure")
        tm = Time(x[peak] + ZERO - corr[peak], format="jd", scale="utc")
        print("Spacecraft timestamp before readout correction", tm.isot, "UTC", flush=True)
        meta = dict(
            ra=h[0].header["RA_OBJ"],
            dec=h[0].header["DEC_OBJ"],
            slice=h[1].header["TIMSLICE"],
            obs=h[1].header["DATE-OBS"],
            stop=h[1].header["DATE-END"],
            start_bkjd=h[1].header["TSTART"],
            end_bkjd=h[1].header["TSTOP"],
            first_correction=float(d["TIMECORR"][0]),
            last_correction=float(d["TIMECORR"][-1]),
        )
        write_csv(pd.DataFrame([meta]), DERIVED / "hi-k2-header.csv")
        print("Short integrations", h[1].header["NUM_FRM"], "duration", CADENCE * DAY, flush=True)
        save_arrays(
            DERIVED / "hi-k2-detector.npz",
            counts=raw,
            sky=bg,
            cosmic=cosmic,
            rolling=roll,
            timecorr=corr,
            cadence=d["CADENCENO"][use].astype("<i4"),
        )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--fetch", action="store_true")
    if p.parse_args().fetch:
        fetch()
    else:
        vectors()
        extras()
        all_stars = controls()
        print(
            all_stars[all_stars.cadence == PEAK][
                ["epic", "arcmin", "mag", "channel", "quality"]
            ].to_string(index=False)
        )
        write_csv(all_stars, DERIVED / "hi-k2-controls.csv")
