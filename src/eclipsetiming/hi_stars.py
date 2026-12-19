"""Recover the local sky-to-detector map in the HI-1 images and the time at the barycentre."""

import argparse
from dataclasses import dataclass
from functools import lru_cache
from pathlib import Path

import numpy as np
import pandas as pd
from astropy.io import fits
from astropy.time import Time
from astropy.wcs import WCS
from scipy.interpolate import CubicSpline
from scipy.ndimage import gaussian_filter, maximum_filter
from scipy.spatial import cKDTree

from .core import BJD0, DAY, ROOT, C, table, write_csv
from .hi_fetch import DEC, RA, SOURCE, STORE

WORK = ROOT / "data/work/stereo"
RADIUS = 32


@lru_cache
def vectors(side, year):
    text = (STORE / f"{side}{year}-vectors.txt").read_text()
    data = text.split("$$SOE")[1].split("$$EOE")[0].strip().splitlines()
    arr = np.array([[float(row.split(",")[k]) for k in (0, 2, 3, 4)] for row in data])
    if not np.allclose(np.diff(arr[:, 0]), 0.5):
        raise ValueError("Unexpected JPL cadence")
    return CubicSpline(arr[:, 0] - BJD0, arr[:, 1:], extrapolate=False)


def tt(side, times):
    epochs = Time(times, format="isot", scale="utc").tdb
    t = epochs.jd - BJD0
    yr = np.array([int(d[:4]) for d in times])
    xyz = np.zeros((len(times), 3))
    for key in np.unique(yr):
        xyz[yr == key] = vectors(side, key)(t[yr == key])
    ra, dec = np.deg2rad([RA, DEC])
    direction = np.array([np.cos(ra) * np.cos(dec), np.sin(ra) * np.cos(dec), np.sin(dec)])
    shift = xyz @ direction / C
    if not np.isfinite(shift).all() or max(abs(shift)) > 600:
        raise ValueError("Unusable spacecraft position")
    return t + shift / DAY, shift


@lru_cache
def field(year):
    cat = table("gaia-near", STORE)
    deg = (year - 2017.5) / 3600000
    x = cat.ra + deg * cat.pmra.fillna(0) / np.cos(np.deg2rad(cat.dec))
    y = cat.dec + deg * cat.pmdec.fillna(0)
    return cat, np.column_stack((x, y))


@dataclass
class Stamp:
    name: str
    h: fits.Header
    image: np.ndarray
    origin: np.ndarray
    cat: pd.DataFrame
    xy: np.ndarray

    @classmethod
    def read(cls, p):
        with np.load(p, allow_pickle=False) as z:
            h = fits.Header.fromstring(bytes(z["header"]))
            ox, ex, oy, ey = z["bounds"]
            if h["NAXIS1"] != 1024 or h["NAXIS2"] != 1024 or ex - ox > 145 or ey - oy > 89:
                raise ValueError("Invalid HI1 stamp")
            data = z["image"].astype(float)
            if (ey - oy, ex - ox) != data.shape:
                raise ValueError("Wrong row selection")
        origin = np.array([ox, oy])
        year = int(h["DATE-AVG"][:4])
        cat, coords = field(year)
        w = WCS(h, key="A", fix=False, naxis=2)
        xy = w.all_world2pix(coords, 0) - origin
        return cls(p.stem, h, data, origin, cat, xy)

    @property
    def target(self):
        return int(np.flatnonzero(self.cat.source_id == SOURCE).item())


def locate(data):
    """Detect local maxima after suppressing the very broad foreground."""
    z = data
    signal = gaussian_filter(z, 0.55) - gaussian_filter(z, 3.0)
    scatter = 1.4826 * np.median(abs(z - gaussian_filter(z, 0.9)))
    maxima = (maximum_filter(signal, 3) == signal) & (signal > max(5 * scatter, 60))
    maxima[:3, :] = maxima[-3:, :] = False
    maxima[:, :3] = maxima[:, -3:] = False
    iy, ix = np.nonzero(maxima)
    if len(ix) < 6:
        raise ValueError("Not enough bright peaks")
    delta = np.arange(-2, 3)
    pix = z[iy[:, None, None] + delta[None, :, None], ix[:, None, None] + delta[None, None, :]]
    edge = np.maximum(abs(delta[None, :]), abs(delta[:, None])) == 2
    sky = np.median(pix[:, edge], axis=1)
    part = np.maximum(pix[:, 1:4, 1:4] - sky[:, None, None], 0)
    total = part.sum(axis=(1, 2))
    ok = total > max(10 * scatter, 1)
    u = ix[ok] + (part[ok].sum(axis=1) @ delta[1:-1]) / total[ok]
    v = iy[ok] + (part[ok].sum(axis=2) @ delta[1:-1]) / total[ok]
    return np.column_stack((u, v)), total[ok]


def register(d):
    """Offset voting followed by a clipped local affine fit that excludes the target."""
    loc, power = locate(d.image)
    eligible = d.cat.phot_g_mean_mag.to_numpy() < 11.3
    eligible[d.target] = False
    points = d.xy[eligible]
    peaks = loc[np.argsort(-power)[:60]]
    delta = (peaks[:, None, :] - points[None, :, :]).reshape(-1, 2)
    edges = np.arange(-RADIUS - 0.5, RADIUS + 1)
    hist = np.histogram2d(delta[:, 0], delta[:, 1], bins=(edges, edges))[0]
    vote = gaussian_filter(hist, 1.25, mode="constant")
    offset = np.array(np.unravel_index(vote.argmax(), vote.shape)) - RADIUS
    h = np.column_stack([np.ones(len(d.xy)), d.xy - d.xy[d.target]])
    current = d.xy + offset
    tree = cKDTree(loc)
    for tolerance in [3, 1.8, 1, 0.7, 0.5, 0.4]:
        dist, idx = tree.query(current)
        ok = eligible & (dist < tolerance)
        ok &= np.bincount(idx[ok], minlength=len(loc))[idx] == 1
        if ok.sum() < 6:
            raise ValueError("Insufficient matched stars")
        coeff, _, rank, _ = np.linalg.lstsq(h[ok], loc[idx[ok]] - d.xy[ok], rcond=None)
        if rank < 3:
            raise ValueError("Singular plate model")
        current = d.xy + h @ coeff
    residuals = np.linalg.norm(current[ok] - loc[idx[ok]], axis=1)
    center = current[d.target]
    if min(*center, *(np.array(d.image.shape[::-1]) - center)) < 9:
        raise ValueError("Target near edge")
    return current, dict(
        dx=coeff[0, 0],
        dy=coeff[0, 1],
        dxx=coeff[1, 0],
        dxy=coeff[2, 0],
        dyx=coeff[1, 1],
        dyy=coeff[2, 1],
        x=center[0],
        y=center[1],
        anchors=int(ok.sum()),
        rms_pix=np.sqrt(np.mean(residuals**2)),
    )


def positions(d, rec):
    matrix = np.array([[rec.dxx, rec.dyx], [rec.dxy, rec.dyy]])
    return d.xy + [rec.dx, rec.dy] + (d.xy - d.xy[d.target]) @ matrix


def quality(h, rec):
    if h["N_IMAGES"] != 30 or h["NMISSING"] != 0:
        return "flags"
    area = (1 + rec["dxx"]) * (1 + rec["dyy"]) - rec["dxy"] * rec["dyx"]
    if rec["anchors"] < 12 or rec["rms_pix"] >= 0.3 or abs(area - 1) > 0.02:
        return "weak astrometry"
    return "ok"


def files(side, dates):
    for day in dates:
        if len(day) not in (4, 6, 8) or not day.isdecimal():
            raise ValueError("Supply a year, month or day of observation")
        yield from sorted((STORE / "cut").glob(day.ljust(8, "?") + "_*_s4h1" + side.upper() + ".npz"))


def run(side, dates, out):
    rows = []
    for p in files(side, dates):
        d = Stamp.read(p)
        h = d.h
        info = dict(
            file=d.name,
            utc=h["DATE-AVG"],
            side=side,
            exptime=h["EXPTIME"],
            n=h["N_IMAGES"],
            missing=h["NMISSING"],
            ox=d.origin[0],
            oy=d.origin[1],
            raw_median=np.median(d.image),
        )
        try:
            xy, rec = register(d)
            info.update(rec)
            info.update(status=quality(h, rec))
        except ValueError as e:
            info.update(status=str(e))
        rows.append(info)
    if not rows:
        raise ValueError("No HI-1 cutouts found for the specified dates")
    df = pd.DataFrame(rows).sort_values("utc")
    if not df.file.is_unique:
        raise ValueError("Overlapping date selections")
    df["btjd"], df["delay"] = tt(side, df.utc.tolist())
    print(df.status.value_counts().to_string())
    if "anchors" in df:
        print(
            df[["dx", "dy", "anchors", "rms_pix", "delay", "raw_median"]].describe().round(3).to_string()
        )
    write_csv(df, out)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("side", choices=["a", "b"])
    p.add_argument("dates", nargs="+")
    p.add_argument("--out", type=Path, required=True)
    args = p.parse_args()
    run(args.side, args.dates, args.out)
