"""Check for known moving objects as seen by Kepler and TESS at the measured peaks."""

import argparse
import json

import numpy as np
import pandas as pd
from astropy.coordinates import SkyCoord, get_body_barycentric_posvel
from astropy.time import Time
from scipy.interpolate import CubicSpline

from .core import AU, BJD0, DERIVED, ephemeris, table, targets, write_csv
from .fetch import get, save
from .hi_fetch import STORE, TIC
from .hi_flash_data import vectors

API = "https://ssd-api.jpl.nasa.gov/sb_ident.api"


def observer(t, mission):
    v = table("hi-" + mission + "-vectors", DERIVED)
    spline = CubicSpline(v.jd_tdb.to_numpy() - BJD0, v.iloc[:, 1:].to_numpy(), extrapolate=False)
    sun, speed = get_body_barycentric_posvel("sun", t)
    at = t.tdb.jd - BJD0
    xyz = spline(at) / AU - sun.xyz.to_value("AU")
    vel = spline(at, nu=1) / AU - speed.xyz.to_value("AU/d")
    return np.r_[xyz, vel]


def params(t, mission, limit="19.5", radius="0.70"):
    o = targets().loc[TIC]
    p = SkyCoord(o.ra, o.dec, unit="deg")
    return {
        "obs-time": t.utc.strftime("%Y-%m-%d_%H:%M:%S"),
        "xobs-hel": ",".join(f"{x:.12f}" for x in observer(t, mission)),
        "fov-ra-center": p.ra.to_string(unit="hourangle", sep="-", precision=2, pad=True),
        "fov-dec-center": p.dec.to_string(unit="deg", sep="-", precision=2, pad=True),
        "fov-ra-hwidth": radius,
        "fov-dec-hwidth": radius,
        "vmag-lim": limit,
        "two-pass": "true",
        "suppress-first-pass": "true",
        "mag-required": "true",
    }


DATES = {
    "k2": {
        146705: "2017-07-05T03:25:38.904",
        145409: "2017-06-08T15:51:38.502",
        145226: "2017-06-04T22:06:58.723",
        147951: "2017-07-30T14:28:26.258",
    },
    "s72": {3082: "2023-11-21T19:30:07.031"},
}


def save_vectors(sector=72):
    data = ephemeris(sector).read_text()
    if "(-95)" not in data or "Solar System Barycenter (0)" not in data:
        raise ValueError("Unexpected TESS vector file")
    lines = data.split("$$SOE")[1].split("$$EOE")[0].strip().splitlines()
    v = np.array([[float(r.split(",")[j]) for j in (0, 2, 3, 4)] for r in lines])
    write_csv(
        pd.DataFrame(v, columns=["jd_tdb", "x_km", "y_km", "z_km"]),
        DERIVED / f"hi-s{sector}-vectors.csv",
    )


def query(mission, number, date, download):
    t = Time(date, format="isot", scale="utc")
    q = params(t, mission)
    path = STORE / f"{mission}-movers-{number}.json"
    if not path.exists() and download:
        b = get(API, post=False, **q)
        if "n_second_pass" not in json.loads(b):
            raise ValueError(b[:200])
        save(path, b)
    info = json.loads(path.read_bytes())
    summary = info["summary"]
    for k, v in q.items():
        if k == "obs-time":
            v = v.replace("_", " ")
        if str(summary[k]) != str(v):
            raise ValueError((k, summary[k], v))
    n = int(info["n_second_pass"])
    stars = info.get("data_second_pass", [])
    if len(stars) != n:
        raise ValueError("Incomplete JPL response")
    rows = []
    for r in stars:
        ra = float(r[7])
        dec = float(r[8])
        rows.append(
            dict(
                camera=mission,
                label=number,
                utc=date,
                name=r[0],
                ra=r[1],
                dec=r[2],
                separation_as=float(r[5]),
                V=float(r[6]),
                east_as_h=ra,
                north_as_h=dec,
            )
        )
    print(
        mission, number, n, "closest", min((r["separation_as"] for r in rows), default=None), flush=True
    )
    return dict(
        camera=mission,
        label=number,
        utc=date,
        objects=n,
        inside_60=sum(r["separation_as"] < 60 for r in rows),
        **q,
    ), rows


def store_group(entries, download, stem):
    checks = []
    rows = []
    for mission, number, utc in entries:
        meta, part = query(mission, number, utc, download)
        checks.append(meta)
        rows.extend(part)
    write_csv(pd.DataFrame(checks), DERIVED / f"{stem}-check.csv")
    write_csv(pd.DataFrame(rows), DERIVED / f"{stem}-objects.csv")


def run(download):
    vectors()
    for sector in (45, 46, 72):
        save_vectors(sector)
    # Keep the first search and later additions separate.
    first = [("k2", 146705), ("s72", 3082), ("k2", 145409), ("k2", 145226), ("k2", 147951)]
    store_group([(m, n, DATES[m][n]) for m, n in first], download, "hi-moving")
    extra = [
        ("s45", 1430, "2021-11-18T10:33:56.306"),
        ("s46", 1777, "2021-12-19T13:33:55.615"),
        ("s72", 5087, "2023-11-29T09:40:06.732"),
        ("k2", 148914, "2017-08-19T06:44:07.607"),
    ]
    store_group(extra, download, "hi-moving-extra")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--fetch", action="store_true")
    run(p.parse_args().fetch)
