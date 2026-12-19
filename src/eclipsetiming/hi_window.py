"""Locate pre-conjunction HI-1 observing windows using the two spacecraft positions."""

import argparse

import numpy as np
from astropy.coordinates import get_body_barycentric
from astropy.time import Time

from .core import BJD0
from .hi_fetch import position
from .hi_stars import vectors


def centres(side, year, flip=False):
    """Dates when the Sun from the spacecraft passes the nominal centre longitude."""
    position(side, year)
    tm = np.arange(Time(f"{year}-01-01").jd, Time(f"{year + 1}-01-01").jd, 0.5)
    solar = get_body_barycentric("sun", Time(tm, format="jd", scale="tdb")).xyz.to_value("km").T
    x, y, z = (solar - vectors(side, year)(tm - BJD0)).T
    eps = np.deg2rad(23.43928)
    longitude = np.rad2deg(np.arctan2(y * np.cos(eps) + z * np.sin(eps), x))
    middle = 140.0 if (side == "a") != flip else 168.0
    delta = (longitude - middle + 180) % 360 - 180
    before = np.where((delta[1:] >= 0) & (delta[:-1] < 0))[0]
    for j in before:
        when = Time(tm[j] - 0.5 * delta[j] / (delta[j + 1] - delta[j]), format="jd", scale="tdb")
        yield when.utc.isot[:16]


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("side", choices=["a", "b"])
    p.add_argument("first", type=int)
    p.add_argument("last", type=int)
    p.add_argument("--flip", action="store_true")
    a = p.parse_args()
    for year in range(a.first, a.last + 1):
        for date in centres(a.side, year, a.flip):
            print(a.side, date)
