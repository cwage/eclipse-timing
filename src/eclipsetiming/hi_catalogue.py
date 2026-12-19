"""Record the UKSSDC flags and check the published 263-object STEREO table by position."""

import argparse
import io
import re

import numpy as np
import pandas as pd
from astropy.coordinates import SkyCoord
from astropy.io import fits

from .core import DERIVED, write_csv
from .fetch import get, save
from .hi_archive import PILOT
from .hi_batch import dates, windows
from .hi_fetch import DEC, RA, STORE, directory
from .infrared import API
from .prior import parse

WRAIGHT = "J/MNRAS/416/2477/tablea1"
FLAGS = "https://www.ukssdc.ac.uk/solar/stereo/info/"


def fetch():
    # An independent check of one range extraction against the original full file.
    pilot = STORE / (PILOT + ".fts")
    if not pilot.is_file():
        payload = get(directory(PILOT[:8], "a") + pilot.name)
        h = fits.Header.fromfile(io.BytesIO(payload))
        if (
            h["NAXIS1"] != 1024
            or h["NAXIS2"] != 1024
            or h["DETECTOR"] != "HI1"
            or h["OBSRVTRY"] != "STEREO_A"
            or len(payload) != 4230720
        ):
            raise ValueError("Unexpected full pilot frame")
        save(pilot, payload)
    for side in ("a", "b"):
        path = STORE / f"hi1{side}_bad.txt"
        if not path.is_file():
            data = get(FLAGS + path.name)
            if b".fts" not in data or path.name.encode() not in data:
                raise ValueError(f"Invalid {path.name}")
            save(path, data)
    p = STORE / "wraight.tsv"
    if not p.exists():
        data = get(API, post=False, **{"-source": WRAIGHT, "-out.max": "300", "-out.all": "1"})
        if len(parse(data, WRAIGHT)) != 263:
            raise ValueError("Wraight catalogue changed")
        save(p, data)


def closest():
    data = pd.DataFrame(parse((STORE / "wraight.tsv").read_bytes(), WRAIGHT))
    if len(data) != 263:
        raise ValueError("Incomplete Wraight 2011 list")
    sky = SkyCoord(data.RAJ2000.astype(float), data.DEJ2000.astype(float), unit="deg")
    d = SkyCoord(RA, DEC, unit="deg").separation(sky).deg
    i = np.argmin(d)
    return pd.DataFrame(
        [
            dict(
                cat=WRAIGHT,
                count=len(d),
                separation_deg=d[i],
                n_within_10arcmin=sum(d < 1 / 6),
                name=data.SimID.iloc[i],
                period_days=data.Per.iloc[i],
                entry=data.recno.iloc[i],
            )
        ]
    )


def flags():
    days = {(rec.side, day): rec.visit for rec in windows() for day in dates(rec)}
    rows = []
    for side in ("a", "b"):
        data = (STORE / f"hi1{side}_bad.txt").read_text()
        for ln in data.splitlines():
            if ln.startswith(";") or not ln.strip():
                continue
            items = ln.split()
            m = re.fullmatch(r"(\d{8})_\d{6}_s4h1" + side.upper() + r"\.fts", items[0])
            if m and (side, m[1]) in days:
                rows.append((days[(side, m[1])], items[0][:-4], " ".join(items[1:])))
    return pd.DataFrame(rows, columns=["visit", "file", "flag"]).drop_duplicates()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--fetch", action="store_true")
    args = parser.parse_args()
    if args.fetch:
        fetch()
    c = closest()
    f = flags()
    print(c.to_string(index=False))
    print(f.groupby(["visit", "flag"]).size().to_string())
    write_csv(c, DERIVED / "hi-wraight.csv")
    write_csv(f, DERIVED / "hi-flags.csv")


if __name__ == "__main__":
    main()
