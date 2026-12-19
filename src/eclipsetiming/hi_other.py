"""Check other public survey catalogues for the 1E 1022.6+1121 field."""

import argparse
import io
import re

import pandas as pd
from astropy.coordinates import SkyCoord
from astropy.io.votable import parse_single_table

from .core import DERIVED, write_csv
from .fetch import get, save
from .hi_fetch import DEC, RA, STORE
from .infrared import API
from .prior import parse

OLDER = STORE / "other"
CATALOGUES = {
    "lamost-low": "V/156/dr7lrs",
    "lamost-medium": "V/156/dr7mrs",
    "rave": "III/283/ravedr6",
    "galah-starhorse": "J/A+A/673/A155/galahdr3",
    "lamost-afgk": "V/156/dr7slrs",
    "lamost-repeat": "V/156/dr7melrs",
    "apogee": "III/286/catalog",
    "rotse": "J/AJ/119/1901/table1",
}


def vizier():
    failures = []
    for name, source in CATALOGUES.items():
        path = OLDER / (name + ".tsv")
        try:
            if not path.exists():
                content = get(
                    API,
                    post=False,
                    **{
                        "-source": source,
                        "-out.max": "100",
                        "-out.all": "1",
                        "-c": f"{RA} {DEC}",
                        "-c.rs": "10",
                    },
                )
                parse(content, source)
                save(path, content)
            rows = parse(path.read_bytes(), source)
            print(name, len(rows), list(rows[0])[:12] if rows else "", flush=True)
        except (OSError, ValueError, RuntimeError) as e:
            failures.append(name)
            print(name, str(e)[:130])
    if failures:
        raise RuntimeError(f"Catalogues unavailable: {failures}")


KASI = "https://data.kasi.re.kr/vo/stardb/"
NSVS = 10258899
TYCHO = "I/239/tyc_main"


def check_archives(download=False):
    cone = OLDER / "nsvs.xml"
    tycho = OLDER / "tycho.tsv"
    export = OLDER / "nsvs-export.txt"
    if download:
        if not cone.is_file():
            data = get(KASI + "NSVS/conesearch/nsvs_conesearch.php", RA=RA, DEC=DEC, SR=0.01)
            if b"10258899" not in data or b"<VOTABLE" not in data:
                raise ValueError("Unexpected NSVS table")
            save(cone, data)
        if not tycho.is_file():
            data = get(
                API,
                post=False,
                **{"-source": TYCHO, "-out.all": "1", "-c": f"{RA} {DEC}", "-c.rs": "15"},
            )
            parse(data, TYCHO)
            save(tycho, data)
        if not export.is_file():
            data = get(KASI + "lightcurve/nsvs_lightcurve_data.php", id=NSVS)
            if b"total number of data points" not in data:
                raise ValueError("Unexpected NSVS export")
            save(export, data)
        return
    d = parse_single_table(io.BytesIO(cone.read_bytes())).to_table()
    match = [r for r in d if str(r["unique_id"]).strip() == str(NSVS)]
    if len(match) != 1:
        raise ValueError("Expected one NSVS match")
    r = match[0]
    distance = (
        SkyCoord(float(r["ra"]), float(r["dec"]), unit="deg")
        .separation(SkyCoord(RA, DEC, unit="deg"))
        .arcsec
    )
    if distance > 2:
        raise ValueError("Mismatched NSVS source")
    body = re.sub("<[^>]+>", " ", export.read_text())
    n = re.search(r"total number of data points\s*=\s*(\d+)", body)
    if n is None:
        raise ValueError("Unknown export format")
    (a,) = parse(tycho.read_bytes(), TYCHO)
    rows = [
        dict(
            survey="NSVS",
            identifier=str(NSVS),
            separation_as=distance,
            measurements=int(r["number_of_good_data_points"]),
            magnitude=float(r["median_ROTSE_mag"]),
            scatter=float(r["mag_scatter"]),
            exported=int(n[1]),
            annex="",
        ),
        dict(
            survey="Tycho",
            identifier="-".join(a["TYC"].split()),
            separation_as=float(a["_r"]),
            measurements=int(a["Nphoto"]),
            magnitude=float(a["VTmag"]),
            scatter=float(a["VTscat"]),
            exported=None,
            annex=a["morePhoto"],
        ),
    ]
    out = pd.DataFrame(rows)
    print(out.to_string(index=False))
    write_csv(out, DERIVED / "hi-old-surveys.csv")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--vizier", action="store_true")
    p.add_argument("--older", action="store_true")
    p.add_argument("--prepare", action="store_true")
    args = p.parse_args()
    if args.vizier:
        vizier()
    if args.older:
        check_archives(True)
    if args.prepare:
        check_archives(False)
