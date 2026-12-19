"""Create a local reader for every retained exposure of EPIC 248817572 in K2 and TESS."""

import argparse
import base64
import json
from pathlib import Path

import numpy as np
from astropy.coordinates import SkyCoord
from astropy.time import Time
from scipy.interpolate import CubicSpline

from .core import BJD0, DAY, DERIVED, RESULTS, ROOT, C, table, targets
from .hi_fetch import TIC
from .hi_flash_reductions import products
from .hi_flash_tess import other_orbit
from .hi_flash_tess_data import PEAKS
from .hi_k2 import read as k2
from .hi_tess import read as tess

HERE = Path(__file__).parent
KEYS = {0: [1534, 334, 165, 2650, 3476], **{k: list(v) for k, v in PEAKS.items()}}


def time_utc(t, o, k):
    # Invert the same observer projection used to place the TESS time stamps.
    v = table(f"hi-s{k}-vectors", DERIVED)
    spline = CubicSpline(v.jd_tdb.to_numpy() - BJD0, v.iloc[:, 1:].to_numpy(), extrapolate=False)
    unit = SkyCoord(o.ra, o.dec, unit="deg").cartesian.xyz.value
    tb = t.copy()
    for _ in range(3):
        tb = t - (spline(tb) @ unit) / (C * DAY)
    stamps = Time(BJD0 + tb, format="jd", scale="tdb").utc
    a = table("hi-tess-controls", DERIVED).query("sector==@k").drop_duplicates("idx")
    if (
        np.max(
            abs(
                (
                    stamps[a.idx.to_numpy()]
                    - Time(a.utc.to_numpy(dtype=str), format="isot", scale="utc")
                ).sec
            )
        )
        > 0.01
    ):
        raise ValueError("Failed to recover original TESS time")
    return stamps.unix


def arrays(o):
    d = k2()
    record = table("hi-flash-clock", RESULTS)
    if not np.array_equal(d["cadenceno"], record.cadence.to_numpy()):
        raise ValueError("Wrong Kepler times")
    utc = Time(record.utc_approx.to_numpy(dtype=str), format="isot", scale="utc").unix
    a = d["pixels"].copy()
    a[:, ~d["allpix"]] = np.nan
    events = table("hi-k2-events", RESULTS).query("method=='sap' and phase==0")
    yield (
        0,
        d["t"],
        d["flux"],
        utc,
        a,
        d["mask"],
        d["cadenceno"],
        np.zeros(len(utc), dtype=int),
        events.btjd.to_numpy(),
    )
    mid = table("hi-tess-midpoints", RESULTS)
    for k, t, pix, mask, _ in tess():
        q, _ = products(k)
        if not np.array_equal(q.btjd, t):
            raise ValueError("TESS measurement grid has changed")
        rows = mid[mid.sector == k]
        centers = o.epoch_btjd + o.inner_days * rows.cycle.to_numpy() + rows.half_s.to_numpy() / DAY
        yield (
            k,
            t,
            q.custom.to_numpy(),
            time_utc(t, o, k),
            pix,
            mask,
            q.cadence.to_numpy(),
            q.quality.to_numpy(),
            centers,
        )


def compact(v):
    return [float(x) if np.isfinite(x) else None for x in np.round(v, 5)]


def records():
    o = targets().loc[TIC]
    streams = []
    for k, t, f, utc, pix, mask, number, flag, centers in arrays(o):
        if pix.shape != (len(f), 13, 13) or np.any(~np.isfinite(pix[:, mask])):
            raise ValueError("Invalid pixel images")
        actual = pix[:, mask].astype(float).sum(axis=1)
        if not np.allclose(actual, f, rtol=2e-7):
            raise ValueError("Image sum and photometry differ")
        if not (np.diff(t) > 0).all() or not (np.diff(utc) > 0).all():
            raise ValueError("Chronology error")
        before = other_orbit(t, f, t, -o.inner_days)
        after = other_orbit(t, f, t, o.inner_days)
        idx = np.abs(t[:, None] - centers[None, :]).argmin(axis=0)
        if max(abs(t[idx] - centers)) > np.median(np.diff(t)):
            raise ValueError("Missing central measurement")
        cadence = float(np.median(np.diff(utc)))
        samples = dict(
            id=k,
            summary=f"TESS · Sector {k}" if k else "Kepler · K2 Campaign 14",
            spacing=round(cadence, 3),
            mask=np.flatnonzero(mask).tolist(),
            t=t.round(9).tolist(),
            flux=compact(f),
            before=compact(before),
            after=compact(after),
            utc=np.rint(utc * 1000).astype(np.int64).tolist(),
            numbers=number.astype(int).tolist(),
            quality=flag.astype(int).tolist(),
            peak=float(np.nanmax(pix)),
            indices=KEYS[k],
            eclipses=idx.tolist(),
            pixels=base64.b64encode(pix.astype("<f4").tobytes()).decode("ascii"),
        )
        print(k, len(t), len(idx), round(cadence, 3), len(samples["pixels"]))
        if k == 72 or k == 0:
            j = KEYS[k][0]
            print("Excess", 100 * (f[j] / ((before[j] + after[j]) / 2) - 1))
        streams.append(samples)
    if sum(len(s["t"]) for s in streams) != 18232:
        raise ValueError("Unexpected number of exposures")
    return dict(period=o.inner_days, streams=streams)


def render(folder):
    data = json.dumps(records(), separators=(",", ":"), allow_nan=False)
    if "<" in data:
        raise ValueError("Unexpected markup")
    html = (HERE / "hi_viewer.html").read_text()
    html = html.replace("/*JS*/", (HERE / "hi_viewer.js").read_text()).replace("/*DATA*/null", data)
    folder.mkdir(parents=True, exist_ok=True)
    dest = folder / "bursts.html"
    if dest.exists() and dest.read_text() == html:
        print("Verified", dest.name)
        return
    with dest.open("x") as f:
        f.write(html)
    print(dest.name, "created")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out", type=Path, default=ROOT)
    render(p.parse_args().out)
