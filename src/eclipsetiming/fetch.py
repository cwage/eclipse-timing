"""Read public observing products. Existing downloads are never replaced."""

import argparse
import csv
import io
import json
import tempfile
import time
import urllib.error
import urllib.parse
import urllib.request
import zipfile
from pathlib import Path

from astropy.io import fits

from .core import BJD0, RAW, TARGETS, cutout, ephemeris, table, targets

TESS = "https://mast.stsci.edu/tesscut/api/v0.1/"
JPL = "https://ssd.jpl.nasa.gov/api/horizons.api"
TAP = "https://gea.esac.esa.int/tap-server/tap/sync"
GAIA = "https://gea.esac.esa.int/data-server/data"
PRODUCTS = ("EPOCH_PARAMETERS_RVS_SINGLE", "EPOCH_SPECTRUM_RVS", "EPOCH_PHOTOMETRY", "EPOCH_ASTROMETRY")


def get(url: str, *, post: bool = False, **params: object) -> bytes:
    body = urllib.parse.urlencode(params)
    if body and not post:
        url += "?" + body
    req = urllib.request.Request(url, data=body.encode() if post else None)
    for attempt in range(4):
        try:
            with urllib.request.urlopen(req, timeout=130) as response:
                return response.read()
        except urllib.error.HTTPError as err:
            if err.code not in (429, 500, 502, 503, 504) or attempt == 3:
                raise RuntimeError(f"{url} {err.code}: {err.read()[:300]!r}") from err
            time.sleep(max(5 * (attempt + 1), int(err.headers.get("Retry-After", "0"))))
        except OSError:
            if attempt == 3:
                raise
            time.sleep(3 * (attempt + 1))
    raise RuntimeError(url)


def save(file: Path, data: bytes) -> None:
    file.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.NamedTemporaryFile(dir=file.parent) as tmp:
        tmp.write(data)
        tmp.flush()
        file.hardlink_to(tmp.name)
    print(file.name, len(data), flush=True)


def rows(query: str) -> bytes:
    data = get(TAP, post=True, REQUEST="doQuery", LANG="ADQL", FORMAT="csv", QUERY=query)
    if b"source_id" not in data.splitlines()[0]:
        raise ValueError(data[:250])
    return data


def gaia(tic: int, star) -> None:
    for product in PRODUCTS:
        path = RAW / f"{star.source_id}-{product}.csv"
        if not path.exists():
            raw = get(
                GAIA,
                ID=star.source_id,
                RELEASE="Gaia DR4",
                FORMAT="csv",
                RETRIEVAL_TYPE=product,
                DATA_STRUCTURE="DATAMODEL_GAIA",
            )
            if (
                not raw.startswith(b"solution_id,source_id,transit_id,")
                or star.source_id.encode() not in raw
            ):
                raise ValueError(f"Unexpected Gaia {product} response for {tic}: {raw[:160]!r}")
            save(path, raw)
    neighbours = RAW / f"neighbours-{tic}.csv"
    if not neighbours.exists():
        q = f"""SELECT source_id,ra,dec,pmra,pmdec,parallax,phot_g_mean_mag,bp_rp
            FROM gaiadr4.gaia_source
            WHERE 1=CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',{star.ra},{star.dec},0.04))
            ORDER BY phot_g_mean_mag"""
        data = rows(q)
        if star.source_id.encode() not in data:
            raise ValueError(f"Central source missing for TIC {tic}")
        save(neighbours, data)


def tess(tic: int, star, *, future_sector: int | None = None) -> list[dict]:
    if future_sector is not None:
        # Keep the original sector lists intact when new observations become available.
        chips = json.loads(get(TESS + "sector", ra=star.ra, dec=star.dec))["results"]
        selected = [x for x in chips if int(x["sector"]) == future_sector]
        if not selected:
            raise ValueError(f"TIC {tic} sector {future_sector} is not in TESScut")
        cutouts(tic, star, selected)
        return selected
    path = RAW / f"sectors-{tic}.json"
    if not path.exists():
        raw = get(TESS + "sector", ra=star.ra, dec=star.dec)
        if not json.loads(raw)["results"]:
            raise ValueError(f"No data for TIC {tic}")
        # A later query can include more data. Pin to the original 2026-12-19 sample.
        original = json.loads(raw)
        original["results"] = [x for x in original["results"] if int(x["sector"]) <= 111]
        save(path, json.dumps(original, separators=(",", ":")).encode())
    chips = json.loads(path.read_bytes())["results"]
    cutouts(tic, star, chips)
    return chips


def cutouts(tic: int, star, chips: list[dict]) -> None:
    for sector in sorted({int(c["sector"]) for c in chips}):
        file = cutout(tic, sector)
        if not file.exists():
            payload = get(
                TESS + "astrocut", ra=star.ra, dec=star.dec, x=13, y=13, units="px", sector=sector
            )
            with zipfile.ZipFile(io.BytesIO(payload)) as z:
                [member] = [name for name in z.namelist() if name.endswith(".fits")]
                data = z.read(member)
            h = fits.getheader(io.BytesIO(data))
            if h["SECTOR"] != sector or f"tess-s{sector:04d}-{h['CAMERA']}-{h['CCD']}" not in {
                entry["sectorName"] for entry in chips
            }:
                raise ValueError("Unexpected sector or chip")
            save(file, data)
        vectors = ephemeris(sector)
        if not vectors.exists():
            head = fits.getheader(file, 1)
            start, stop = int(BJD0) + int(head["TSTART"]) - 1, int(BJD0) + int(head["TSTOP"]) + 2
            data = get(
                JPL,
                format="text",
                COMMAND="'-95'",
                CENTER="'500@0'",
                EPHEM_TYPE="VECTORS",
                VEC_TABLE="1",
                REF_PLANE="FRAME",
                OUT_UNITS="KM-S",
                CSV_FORMAT="YES",
                START_TIME=f"'JD{start}'",
                STOP_TIME=f"'JD{stop}'",
                STEP_SIZE="'3 h'",
            )
            if not all(word in data for word in (b"$$SOE", b"$$EOE", b"TESS (spacecraft)")):
                raise ValueError(data[:180])
            save(vectors, data)


def historical() -> None:
    from .rave import OBSERVATION

    entry = RAW / "rave-ravedr6.tsv"
    if not entry.exists():
        raw = get(
            "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv",
            post=False,
            **{"-source": "III/283/ravedr6", "-out.all": "1", "ObsID": OBSERVATION, "-out.max": 2},
        )
        if not any(OBSERVATION.encode() in s and not s.startswith(b"#") for s in raw.splitlines()):
            raise ValueError("Unexpected RAVE observation")
        save(entry, raw)
    spectrum = RAW / "rave.fits"
    if not spectrum.exists():
        raw = get(f"https://www.rave-survey.org/files/fits/20120527/RAVE_{OBSERVATION}.fits")
        if fits.getheader(io.BytesIO(raw))["ROI"] != OBSERVATION:
            raise ValueError("Wrong RAVE spectrum")
        save(spectrum, raw)
    for name in ("122815-4139.6", "102516+1106.1"):
        file = RAW / f"asas3-{name}.txt"
        if not file.exists():
            raw = get(
                "https://www.astrouw.edu.pl/cgi-asas/asas_cgi_get_data?"
                + name.replace("+", "%2B")
                + ",asas3"
            )
            if b"#desig" not in raw:
                raise ValueError(f"ASAS-3 did not return data for {name}")
            save(file, raw)
    for aid in (150131227, 58632848, 120943015, 10277017):
        file = RAW / f"asas-sn-{aid}.csv"
        if not file.exists():
            raw = get(
                f"https://asassn-v3.ifa.hawaii.edu/v3/stars/{aid}/lc",
                format="csv",
                band="all",
                cols="full",
            )
            if f'"star_id":{aid}'.encode() not in raw or b"bjd,mag,mag_err" not in raw:
                raise ValueError(f"ASAS-SN returned an unexpected table for {aid}")
            save(file, raw)
    wasp = RAW / "wasp-135422623.fits"
    if not wasp.exists():
        raw = get("https://wasp.cerit-sc.cz/download", object="1SWASP J122814.84-413932.9")
        if fits.getheader(io.BytesIO(raw))["OBJNAME"] != "1SWASP J122814.84-413932.9":
            raise ValueError("WASP object mismatch")
        save(wasp, raw)
    asas = RAW / "asas3-360951739.txt"
    if not asas.exists():
        raw = get("https://www.astrouw.edu.pl/cgi-asas/asas_cgi_get_data?124628-7642.4,asas3")
        if b"124628-7642.4" not in raw:
            raise ValueError("ASAS-3 object mismatch")
        save(asas, raw)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "product", choices=["all", "gaia", "tess", "historical"], default="all", nargs="?"
    )
    args = parser.parse_args()
    stars = targets()
    if args.product in ("gaia", "all"):
        nss = RAW / "nss.csv"
        if not nss.exists():
            ids = ",".join(stars.source_id)
            data = rows(f"SELECT * FROM gaiadr4.nss_two_body_orbit WHERE source_id IN ({ids})")
            ids_read = {r["source_id"] for r in csv.DictReader(io.StringIO(data.decode()))}
            if ids_read != set(stars.source_id):
                raise ValueError("Incomplete orbital catalogue")
            save(nss, data)
        for tic in TARGETS:
            gaia(tic, stars.loc[tic])
    if args.product in ("tess", "all"):
        earlier = table("apertures")
        for tic in TARGETS:
            chips = tess(tic, stars.loc[tic])
            sectors = {int(c["sector"]) for c in chips}
            print(
                tic,
                "additional sectors",
                sorted(sectors - set(earlier.loc[earlier.tic == tic, "sector"])),
            )
    if args.product in ("historical", "all"):
        historical()


if __name__ == "__main__":
    main()
