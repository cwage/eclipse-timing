"""Match field stars by detector and original TESS exposure name at four candidate peaks."""

import argparse
import io
import warnings
import zipfile

import numpy as np
import pandas as pd
from astropy.coordinates import SkyCoord
from astropy.io import fits
from astropy.time import Time
from astropy.wcs import WCS, FITSFixedWarning

from .core import BJD0, DERIVED, cutout, table, targets, write_csv
from .fetch import TESS, get, save
from .hi_fetch import STORE, TIC
from .hi_flash_data import DIRECTORY
from .tess import extract

PEAKS = {45: (1430,), 46: (1777,), 72: (3082, 5087)}
WIDTH = 0.18


def geometry(file, sector):
    with fits.open(file) as hd:
        head, d, h = (hd[j].header for j in (0, 1, 2))
    if (h["NAXIS1"], h["NAXIS2"]) != (13, 13):
        raise ValueError("Wrong cutout dimensions")
    if head["SECTOR"] != sector:
        raise ValueError("Wrong sector")
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", FITSFixedWarning)
        wcs = WCS(h)
    x0 = d["1CRV4P"] - d["1CRP4P"]
    y0 = d["2CRV4P"] - d["2CRP4P"]
    return (head["CAMERA"], head["CCD"]), wcs, x0, y0


def selection(k):
    o = targets().loc[TIC]
    stars = table("gaia-near", STORE)
    q = SkyCoord(stars.ra, stars.dec, unit="deg")
    stars["arcmin"] = SkyCoord(o.ra, o.dec, unit="deg").separation(q).arcmin
    stars["sep"] = q.match_to_catalog_sky(q, nthneighbor=2)[1].arcsec
    _, wcs, x0, y0 = geometry(cutout(TIC, k), k)
    x, y = wcs.world_to_pixel(q)
    good = (x + x0 >= 56) & (x + x0 < 2080) & (y + y0 >= 12) & (y + y0 < 2036)
    stars = stars[
        good & (stars.arcmin > 3) & (stars.phot_g_mean_mag.between(9, 11.5)) & (stars.sep > 45)
    ]
    if len(stars) < 6:
        raise ValueError("Too few control stars")
    return stars.nsmallest(6, "arcmin")


def filename(k, r):
    return DIRECTORY / f"TESS-s{k}-{r.source_id}.fits"


def fetch():
    for k in PEAKS:
        camera, _, _, _ = geometry(cutout(TIC, k), k)
        for r in selection(k).itertuples():
            f = filename(k, r)
            if not f.exists():
                payload = get(TESS + "astrocut", ra=r.ra, dec=r.dec, x=13, y=13, units="px", sector=k)
                with zipfile.ZipFile(io.BytesIO(payload)) as z:
                    [member] = [name for name in z.namelist() if name.endswith(".fits")]
                    raw = z.read(member)
                if geometry(io.BytesIO(raw), k)[0] != camera:
                    raise ValueError("Control is on another detector")
                save(f, raw)


def controls():
    for k, peaks in PEAKS.items():
        file = cutout(TIC, k)
        camera, _, _, _ = geometry(file, k)
        _, d = extract(TIC, k, targets().loc[TIC])
        if d is None:
            raise ValueError("Missing target")
        good = d.use[:, 0]
        t = d.t[good]
        with np.load(DERIVED / "curves.npz") as z:
            if not np.array_equal(t, z[f"t{TIC}_s{k}"][:, 0]):
                raise ValueError("Target sample has changed")
        keep = np.min(np.abs(t[:, None] - t[list(peaks)]), axis=1) < WIDTH
        ind = np.flatnonzero(keep)
        with fits.open(file) as h:
            data = h[1].data
            ok = (data["QUALITY"] == 0) & np.isfinite(data["TIME"])
            ix = np.flatnonzero(ok)[good][keep]
            ids = data["FFI_FILE"][ix].astype(str)
            if len(np.unique(ids)) != len(ix):
                raise ValueError("Ambiguous exposure names")
            ut = Time(
                data["TIME"][ix].astype(float) - data["TIMECORR"][ix].astype(float) + BJD0,
                format="jd",
                scale="tdb",
            ).utc.isot
        for r in selection(k).itertuples():
            f = filename(k, r)
            chip, wcs, x0, y0 = geometry(f, k)
            x, y = map(float, wcs.world_to_pixel(SkyCoord(r.ra, r.dec, unit="deg")))
            if (
                chip != camera
                or max(abs(x - 6), abs(y - 6)) > 1
                or not (44 <= x0 <= 2092 - 13 and 0 <= y0 <= 2048 - 13)
            ):
                raise ValueError(("Unexpected control area", f, x0, y0, x, y))
            rows, cols = np.indices((13, 13))
            radius = np.hypot(cols - x, rows - y)
            with fits.open(f) as h:
                data = h[1].data
                if not np.array_equal(data["FFI_FILE"][ix].astype(str), ids):
                    raise ValueError("Controls have different exposures")
                a = data["FLUX"][ix].astype(float)
                sky = np.nanmedian(a[:, radius > 4.7], axis=1)
                flux = (a[:, radius < 2.5] - sky[:, None]).sum(axis=1)
                yield pd.DataFrame(
                    dict(
                        sector=k,
                        camera=chip[0],
                        ccd=chip[1],
                        source_id=r.source_id,
                        mag=r.phot_g_mean_mag,
                        arcmin=r.arcmin,
                        nearest_arcsec=r.sep,
                        x=x0 + x,
                        y=y0 + y,
                        idx=ind,
                        frame=ids,
                        utc=ut,
                        btjd=t[keep],
                        quality=data["QUALITY"][ix].astype(int),
                        flux=flux,
                        sky=sky,
                    )
                )


def run():
    z = pd.concat(list(controls()), ignore_index=True)
    print(
        z.groupby(["sector", "source_id"])
        .agg({"idx": "size", "arcmin": "first", "mag": "first", "quality": "max", "flux": "median"})
        .round(3)
    )
    write_csv(z, DERIVED / "hi-tess-controls.csv")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--fetch", action="store_true")
    if p.parse_args().fetch:
        fetch()
    else:
        run()
