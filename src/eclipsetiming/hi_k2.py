"""Frozen predictions and timing of EPIC 248817572 in K2 campaign 14."""

import argparse
import gzip
import io

import numpy as np
import pandas as pd
from astropy.coordinates import SkyCoord
from astropy.io import fits

from .core import BJD0, DAY, DERIVED, RESULTS, targets, write_csv
from .fetch import get, save
from .hi_archive import save_arrays
from .hi_fetch import STORE, TIC
from .hi_history import models
from .orbit import design

EPIC = 248817572
ZERO = 2454833
FIRST = 3072.71792495
LAST = 3152.42243625
CADENCE = 0.02043359821692
BUCKET = "https://stpubdata.s3.amazonaws.com/k2/public"
FILES = {
    "lightcurves": f"ktwo{EPIC}-c14_llc.fits",
    "target_pixel_files": f"ktwo{EPIC}-c14_lpd-targ.fits.gz",
}


def check(hd):
    hdr = hd[1].header
    if (
        hd[0].header["KEPLERID"] != EPIC
        or hd[0].header["CAMPAIGN"] != 14
        or hd[0].header["CHANNEL"] != 81
        or hd[0].header["DATA_REL"] != 40
        or hdr["NAXIS2"] != 3901
        or hdr["TIMEPIXR"] != 0.5
        or hdr["TIMESYS"] != "TDB"
        or hdr["BJDREFI"] != ZERO
        or hdr["BJDREFF"] != 0
        or abs(hdr["TIMEDEL"] - CADENCE) > 1e-10
        or abs(hdr["TSTART"] - FIRST) > 1e-6
        or abs(hdr["TSTOP"] - LAST) > 1e-6
    ):
        raise ValueError("Wrong K2 product or time convention")
    o = targets().loc[TIC]
    star = SkyCoord(hd[0].header["RA_OBJ"], hd[0].header["DEC_OBJ"], unit="deg")
    if star.separation(SkyCoord(o.ra, o.dec, unit="deg")).arcsec > 2:
        raise ValueError("K2 position mismatch")


def validate_units(buf):
    """These FITS store CHECKSUM without DATASUM. Check every padded unit as written."""
    with fits.open(io.BytesIO(buf), do_not_scale_image_data=True) as hd:
        if hd[2].header["NAXIS1"] != 13 or hd[2].header["NAXIS2"] != 13:
            raise ValueError("Unexpected cutout dimensions")
        check(hd)
        for hdu in hd:
            info = hdu.fileinfo()
            last = info["datLoc"] + info["datSpan"]
            words = np.frombuffer(buf[info["hdrLoc"] : last], dtype=">u4")
            total = int(words.sum(dtype=np.uint64))
            if "CHECKSUM" not in hdu.header or total == 0 or total % 0xFFFFFFFF or last > len(buf):
                raise ValueError("K2 FITS checksum error")
        if last != len(buf):
            raise ValueError("Extra data in K2 file")


def fetch():
    for kind, name in FILES.items():
        path = STORE / name
        if not path.exists():
            raw = get(f"{BUCKET}/{kind}/c14/248800000/17000/{name}")
            validate_units(gzip.decompress(raw) if name.endswith(".gz") else raw)
            save(path, raw)


def archive():
    for name in FILES.values():
        buf = (STORE / name).read_bytes()
        validate_units(gzip.decompress(buf) if name.endswith(".gz") else buf)
    with (
        fits.open(STORE / FILES["lightcurves"]) as hd,
        fits.open(STORE / FILES["target_pixel_files"]) as tp,
    ):
        d = hd[1].data
        t = tp[1].data
        for a, b in [
            ("CADENCENO", "CADENCENO"),
            ("SAP_QUALITY", "QUALITY"),
            ("TIME", "TIME"),
            ("POS_CORR1", "POS_CORR1"),
            ("POS_CORR2", "POS_CORR2"),
        ]:
            if not np.array_equal(d[a], t[b], equal_nan=True):
                raise ValueError(f"Photometry / pixel mismatch in {a}")
        use = (d["SAP_QUALITY"] == 0) & np.isfinite(d["SAP_FLUX"] + d["TIME"])
        ap = tp[2].data.copy()
        # Compare only collected and optimal pixels. The light curve has an extra bit.
        if not np.array_equal(ap & 3, hd[2].data & 3):
            raise ValueError("Different aperture masks")
        img = t["FLUX"][use].astype("<f4")
        allpix = (ap & 1) != 0
        mask = (ap & 2) != 0
        sap = d["SAP_FLUX"][use].astype(float)
        pdc = d["PDCSAP_FLUX"][use].astype(float)
        motion = np.column_stack([t["POS_CORR1"][use], t["POS_CORR2"][use]]).astype(float)
        if not np.isfinite(img[:, allpix]).all() or not np.isfinite(motion).all():
            raise ValueError("Non-finite pixels or motion")
        if np.max(abs(img[:, mask].astype(float).sum(axis=1) - sap)) > 0.1:
            raise ValueError("K2 aperture does not reproduce SAP")
        time = d["TIME"][use].astype(float) + (ZERO - BJD0)
        if (
            (np.diff(time) <= 0).any()
            or hd[1].header["PDCMETHD"] != "noFit"
            or not np.array_equal(pdc, sap)
        ):
            raise ValueError("Unexpected time or PDC data")
        img[:, ~allpix] = 0
        print(f"{use.sum()} of {len(use)} cadences, {mask.sum()} aperture pixels, {allpix.sum()} total")
        keys = [
            "CTYPE1",
            "CTYPE2",
            "CRPIX1",
            "CRPIX2",
            "CRVAL1",
            "CRVAL2",
            "CDELT1",
            "CDELT2",
            "PC1_1",
            "PC1_2",
            "PC2_1",
            "PC2_2",
        ]
        save_arrays(
            DERIVED / "hi-k2.npz",
            t=time,
            flux=sap,
            pixels=img,
            mask=mask,
            allpix=allpix,
            motion=motion,
            cadenceno=t["CADENCENO"][use],
            bkg=d["SAP_BKG"][use],
            wcs=fits.Header({k: tp[2].header[k] for k in keys}).tostring(),
        )


def read():
    with np.load(DERIVED / "hi-k2.npz", allow_pickle=False) as z:
        if z["mask"].shape != (13, 13):
            raise ValueError("Unexpected K2 geometry")
        return dict(z)


def predict(o):
    """Header bounds only. Do not consult campaign measurements or flags here."""
    bounds = (np.array([FIRST, LAST]) + (ZERO - BJD0) - o.epoch_btjd) / o.inner_days
    cycles = np.arange(np.ceil(bounds[0]), np.floor(bounds[1]) + 1)
    x = design(o, cycles)
    times = o.epoch_btjd + cycles * o.inner_days
    rows = []
    for name, clock in models(o).items():
        delay = clock.delay(cycles, x[:, 2])
        rows.append(
            pd.DataFrame(
                dict(model=name, cycle=cycles.astype(int), offset_s=delay, btjd=times + delay / DAY)
            )
        )
    return pd.concat(rows, ignore_index=True)


def forecast():
    data = predict(targets().loc[TIC])
    write_csv(data, RESULTS / "hi-k2-predictions.csv")
    print(data.groupby("model").offset_s.agg(["min", "median", "max"]).round(2).to_string())


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--predict", action="store_true")
    p.add_argument("--fetch", action="store_true")
    p.add_argument("--prepare", action="store_true")
    args = p.parse_args()
    if args.predict:
        forecast()
    if args.fetch:
        fetch()
    if args.prepare:
        archive()
