"""Check the previously excluded H-alpha window by itself on the LAMOST night."""

import argparse
from functools import lru_cache
from pathlib import Path

import numpy as np
import pandas as pd
from astropy.coordinates import SkyCoord, get_body_barycentric_posvel
from astropy.time import Time
from scipy.ndimage import gaussian_filter1d
from scipy.signal import fftconvolve

from .core import DERIVED, RESULTS, C, table, targets, write_csv
from .hi_halpha import HA
from .hi_mrs_models import STEP
from .hi_mrs_profile import kernel
from .hi_north_alignment import scan, versions
from .hi_north_data import load, locked_predictions
from .hi_north_fit import Piece, fixed, spikes
from .hi_surveys import NORTH

SCAN = np.arange(-100.0, 101.0, 4.0)


@lru_cache(maxsize=28)
def broad(model, width, resolution):
    with np.load(DERIVED / "hi-hot-spectra.npz") as z:
        grid = z["R_v"]
        inside = np.abs(grid - C * np.log(HA)) < 2500
        x = grid[inside]
        y = z[f"R_{model}"].astype(float)[inside]
    sigma = np.sqrt((C / (resolution * np.sqrt(8 * np.log(2)))) ** 2 - STEP**2)
    pred = fftconvolve(gaussian_filter1d(y, sigma / STEP), kernel(width), mode="same")
    base = np.median(pred[abs(x - C * np.log(HA)) < 1300])
    return x, 1 - pred / base


class Hydrogen(Piece):
    def line(self, model, rv, width, resolution=None):
        x, y = broad(model, width, resolution or 7500)
        return self.project(np.interp(self.x - rv, x, y))


def earth():
    d = table("hi-north-times", DERIVED)
    o = targets().loc[NORTH]
    direction = SkyCoord(o.ra, o.dec, unit="deg").cartesian.xyz.value
    times = Time(d.utc.tolist(), format="isot", scale="utc")
    _, v = get_body_barycentric_posvel("earth", times)
    _, s = get_body_barycentric_posvel("sun", times)
    return dict(zip(d.lmjm, direction @ (v.xyz - s.xyz).to_value("km/s"), strict=True))


def get_line(q, k, sky, extent=1300, degree=2, avoid=0.0, limit=None):
    w, y, iv, m = q
    x = C * np.log(w / HA)
    valid = (iv > 0) & (m == 0) & (abs(x) <= extent) & (abs(x - sky) > avoid)
    if limit is not None:
        valid &= ~spikes(q, limit)
    if valid.sum() < 100:
        raise ValueError("Not enough points across H-alpha")
    ref = np.median(y[valid])
    weight = ref * np.sqrt(iv[valid])
    terms = np.polynomial.legendre.legvander(x[valid] / extent, degree)
    basis = np.linalg.qr(terms * weight[:, None])[0]
    p = Hydrogen(
        "R", k, C * np.log(w[valid]), w[valid], np.zeros(valid.sum()), weight, basis, np.array([])
    )
    p.y = p.project(1 - y[valid] / ref)
    return p


def variants():
    yield "nominal", {}
    yield "narrow", dict(extent=850.0)
    yield "medium", dict(extent=1100.0)
    yield "linear", dict(degree=1)
    yield "cubic", dict(degree=3)
    yield "sky", dict(avoid=35.0)
    yield "wide_sky", dict(avoid=70.0)
    yield "spikes", dict(limit=6)


def trials(p, arrays):
    times = table("hi-north-times", DERIVED)
    sky = earth()
    saved = {
        name: q[q.arm == "R"]
        for name, q in versions(p)
        if name in ["one", "outer", "same27", "omitted", "omitted_gap"]
    }
    for label, options in variants():
        d = {k: get_line(arrays[f"R3_{k}"], k, sky[k], **options) for k in times.lmjm}
        for sample in (
            ["best", "night", "84743709", "84743732"] if label == "nominal" else ["best", "night"]
        ):
            use = (
                [d[k] for k in times.lmjm[times.signal]]
                if sample == "best"
                else list(d.values())
                if sample == "night"
                else [d[int(sample)]]
            )
            nominal = sum(u.y @ u.y for u in use)
            for name, pred in saved.items():
                grid = np.array([scan(use, pred, j) for j in SCAN])
                gain = grid[:, 0]
                peak = np.argmax(gain)
                j0 = np.flatnonzero(SCAN == 0).item()
                ok = SCAN[gain >= gain[peak] - 1]
                yield dict(
                    sample=sample,
                    variant=label,
                    name=name,
                    points=sum(len(u.x) for u in use),
                    gain=gain[j0],
                    null=nominal,
                    score=np.sqrt(gain[j0]),
                    fraction=grid[j0, 2],
                    free_gain=grid[j0, 1],
                    delta=SCAN[peak],
                    lo=ok[0],
                    hi=ok[-1],
                    best=gain[peak],
                    free_delta=SCAN[grid[:, 1].argmax()],
                    free_best=grid[:, 1].max(),
                )


def control(arrays):
    sky = earth()
    c = table("hi-north-controls", RESULTS)
    for row in c[(c.arm == "R") & (c["corr"] > 0.35)].itertuples():
        k = row.lmjm
        for mask in (0, 35):
            d = get_line(arrays[f"R{row.fibre}_{k}"], k, sky[k], avoid=mask)
            width = np.round(row.width / 5) * 5.0
            gain = np.array(
                [fixed(d.y, d.line(row.model, row.velocity + j, width))["gain"] for j in SCAN]
            )
            yield dict(
                fibre=row.fibre,
                lmjm=k,
                sky_kms=sky[k],
                avoid=mask,
                model=row.model,
                velocity=row.velocity,
                delta=SCAN[gain.argmax()],
                score=np.sqrt(gain.max()),
            )


def run(out):
    p = locked_predictions()
    raw = load()
    fits = pd.DataFrame(trials(p, raw))
    others = pd.DataFrame(control(raw))
    print(
        fits.query("variant=='nominal' and sample in ['best','night']").round(3).to_string(index=False)
    )
    print(others.groupby(["lmjm", "avoid"]).delta.agg(["count", "min", "median", "max"]))
    write_csv(fits, out / "hi-north-hydrogen.csv")
    write_csv(others, out / "hi-north-hydrogen-control.csv")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out", type=Path, default=RESULTS)
    run(p.parse_args().out)
