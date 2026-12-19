"""Retain only four small angular patches per distance plane of the Edenhofer map."""

import argparse
import hashlib
import time
from urllib.error import HTTPError
from urllib.request import Request, urlopen

import numpy as np
from astropy.coordinates import SkyCoord
from astropy.io import fits

from .core import targets
from .fetch import get, save
from .hi_archive import save_arrays
from .hi_other import OLDER

URL = "https://zenodo.org/records/8187943/files/mean_and_std_lbd.fits"
CURVE = "https://zenodo.org/api/records/7811871/files/extinction_curve.txt/content"
TOTAL = 11683771200
NPLANE = 512
PER_CHUNK = 16
HALF = 8
HEADER = OLDER / "edenhofer-hdu.txt"
CURVE_FILE = OLDER / "zgr-extinction.txt"


def block(begin, length):
    target = f"bytes={begin}-{begin + length - 1}"
    expected = f"bytes {begin}-{begin + length - 1}/{TOTAL}"
    for retry in range(4):
        try:
            req = Request(URL, headers={"Range": target})
            with urlopen(req, timeout=150) as f:
                if f.status != 206 or f.headers.get("Content-Range") != expected:
                    raise ValueError("Missing partial FITS response")
                data = f.read(length + 1)
                if len(data) == length:
                    return data
        except HTTPError as e:
            if e.code not in (429, 502, 503, 504) or retry == 3:
                raise
            time.sleep(max(int(e.headers.get("Retry-After", "0")), 10 * (retry + 1)))
        except OSError:
            if retry == 3:
                raise
            time.sleep(10 * (retry + 1))
    raise ValueError("Short read")


def header(download):
    if download and not HEADER.exists():
        save(HEADER, block(0, 5760))
    data = HEADER.read_bytes()
    h = fits.Header.fromstring(data[2880:], sep="")
    if (
        h["EXTNAME"] != "MEAN"
        or h["BITPIX"] != -32
        or h["NAXIS"] != 3
        or [h[f"NAXIS{i}"] for i in (1, 2, 3)] != [1572, 786, 1182]
        or [h[f"CTYPE{i}"] for i in (1, 2, 3)] != ["GLON-CAR", "GLAT-CAR", "distance"]
        or [h[f"CRVAL{i}"] for i in (1, 2, 3)] != [0.0, 0.0, 69.0]
        or h["CDELT3"] != 1.0
        or h["CRPIX3"] != 1.0
    ):
        raise ValueError("Unrecognized dust grid")
    return h


def centres(h):
    q = targets()
    sky = SkyCoord(q.ra.to_numpy(), q.dec.to_numpy(), unit="deg").galactic
    lon = sky.l.wrap_at("180d").degree
    lat = sky.b.degree
    x = lon / h["CDELT1"] + h["CRPIX1"] - 1
    y = lat / h["CDELT2"] + h["CRPIX2"] - 1
    if min(x.min(), y.min(), (h["NAXIS1"] - x - 1).min(), (h["NAXIS2"] - y - 1).min()) < HALF + 1:
        raise ValueError("Patch near map boundary")
    return x, y


def location(first):
    return OLDER / f"edenhofer-{first:04d}.npz"


def fetch():
    h = header(True)
    x, y = centres(h)
    if not CURVE_FILE.exists():
        spec = get(CURVE)
        if not spec.startswith(b"wavelength extinction_curve") or len(spec) != 1678:
            raise ValueError("Missing extinction law")
        save(CURVE_FILE, spec)
    n = h["NAXIS1"]
    m = h["NAXIS2"]
    plane = n * m * 4
    for first in range(0, NPLANE, PER_CHUNK):
        path = location(first)
        if not path.is_file():
            offset = 5760 + plane * first
            count = plane * PER_CHUNK
            raw = block(offset, count)
            fields = np.frombuffer(raw, ">f4").reshape(PER_CHUNK, m, n)
            items = []
            for i, j in zip(np.rint(x).astype(int), np.rint(y).astype(int), strict=True):
                items.append(fields[:, j - HALF : j + HALF + 1, i - HALF : i + HALF + 1])
            patches = np.stack(items)
            if np.any(~np.isfinite(patches)) or patches.min() < 0:
                raise ValueError("Missing density")
            save_arrays(
                path,
                offset=np.array(offset),
                size=np.array(count),
                sha256=np.array(hashlib.sha256(raw).hexdigest()),
                x=x,
                y=y,
                tic=targets().index.to_numpy(),
                values=patches,
            )
            print(path.name, first + 69, "to", first + 68 + PER_CHUNK, "pc", flush=True)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--fetch", action="store_true", required=True)
    p.parse_args()
    fetch()
