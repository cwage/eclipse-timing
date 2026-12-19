"""Cache small detector regions from public STEREO HI-1 Level 0 science files."""

import argparse
import http.client
import io
import re
import tempfile
import time
import urllib.error
import urllib.parse
import urllib.request
import warnings
from concurrent.futures import ThreadPoolExecutor, as_completed
from datetime import date, timedelta

import numpy as np
from astropy.io import fits
from astropy.wcs import WCS, FITSFixedWarning

from .core import RAW
from .fetch import JPL, get, rows, save

TIC = 350100733
SOURCE = "3883240976408010624"
RA = 156.318062349
DEC = 11.101244465
URL = "https://secchi.nrl.navy.mil/postflight/hi_1/L0"
SSC = "https://stereo-ssc.nascom.nasa.gov/data/ins_data/secchi/L0"
STORE = RAW / "stereo"
warnings.simplefilter("ignore", FITSFixedWarning)


def directory(day, side):
    if side not in ("a", "b") or not re.fullmatch(r"[0-9]{8}", day):
        raise ValueError("Invalid mission day")
    if side == "b":
        return f"{SSC}/b/img/hi_1/{day}/"
    return f"{URL}/a/img/{day}/"


def read_directory(link, connection):
    """Reuse the HI-1B data connection for a catalogue of one day's files."""
    if connection is None:
        return get(link)
    for attempt in range(4):
        wait = 2 * 2**attempt
        try:
            connection.request("GET", urllib.parse.urlsplit(link).path)
            with connection.getresponse() as response:
                data = response.read()
                if response.status == 200:
                    return data
                if response.status not in (429, 500, 502, 503, 504) or attempt == 3:
                    raise RuntimeError(f"{link}: HTTP {response.status}")
                wait = max(wait, int(response.getheader("Retry-After", "0")))
        except (OSError, http.client.HTTPException):
            if attempt == 3:
                raise
        connection.close()
        time.sleep(wait)
    raise RuntimeError(link)


def listing(day, side, connection=None):
    name = STORE / f"{side}{day}.txt"
    if name.exists():
        return name.read_text().splitlines()
    html = read_directory(directory(day, side), connection).decode("ascii", "replace")
    files = sorted(set(re.findall(day + r"_[0-9]{6}_s4h1" + side.upper() + r"\.fts", html)))
    if not files and not (
        f"/{day}" in html and re.search(day + r"_[0-9]{6}_s[0-9]h1" + side.upper() + r"\.fts", html)
    ):
        raise ValueError(f"No HI1 files identified in {day} {side}")
    save(name, "".join(f + "\n" for f in files).encode())
    return files


def piece(file, start, stop, connection=None):
    """Bytes [start,stop). Refuse an incomplete response or a shifted range."""
    if not re.fullmatch(r"[0-9]{8}_[0-9]{6}_s4h1[AB]\.fts", file):
        raise ValueError(file)
    full = STORE / file
    if full.exists():
        with full.open("rb") as stream:
            stream.seek(start)
            return stream.read(stop - start)
    link = directory(file[:8], file[-5].lower()) + file
    request = urllib.request.Request(link, headers={"Range": f"bytes={start}-{stop - 1}"})
    for attempt in range(4):
        try:
            if connection is None:
                response = urllib.request.urlopen(request, timeout=40)
            else:
                connection.request(
                    "GET", urllib.parse.urlsplit(link).path, headers=dict(request.header_items())
                )
                response = connection.getresponse()
                if response.status >= 400:
                    response.close()
                    connection.close()
                    raise urllib.error.HTTPError(
                        link, response.status, response.reason, response.headers, None
                    )
            with response as result:
                match = f"bytes {start}-{stop - 1}/"
                if result.status != 206 or not result.headers.get("Content-Range", "").startswith(match):
                    raise ValueError(f"{file} invalid range {result.status}")
                data = result.read()
                if len(data) != stop - start:
                    raise OSError(f"Short read from {file}")
                return data
        except urllib.error.HTTPError as ex:
            if ex.code not in (429, 500, 502, 503, 504) or attempt == 3:
                raise
            time.sleep(max(4 * 2**attempt, int(ex.headers.get("Retry-After", 0))))
        except (OSError, http.client.HTTPException):
            if connection is not None:
                connection.close()
            if attempt == 3:
                raise
            time.sleep(2 * 2**attempt)
    raise RuntimeError(file)


def header(file, connection=None):
    buf = piece(file, 0, 28800, connection)
    h = fits.Header.fromfile(io.BytesIO(buf))
    if not (
        h["DETECTOR"] == "HI1"
        and h["OBSRVTRY"] == "STEREO_" + file[-5]
        and h["NAXIS"] == 2
        and h["NAXIS1"] == h["NAXIS2"] == 1024
        and h["BITPIX"] == 32
        and h.get("BSCALE", 1) == 1
        and h.get("BZERO", 0) == 0
        and h["CTYPE1A"].startswith("RA---")
    ):
        raise ValueError(f"Unexpected geometry for {file}")
    return h


def projection(h):
    return WCS(h, key="A", fix=False, naxis=2).all_world2pix([[RA, DEC]], 0)[0]


def region(h):
    x, y = projection(h)
    if not (np.isfinite(x + y) and 12 < x < 1011 and 65 < y < 958):
        return None
    row = int(round(y))
    col = int(round(x))
    return max(0, col - 72), min(1024, col + 73), row - 44, row + 45


def fetch_behind(day, connection):
    """One connection, sequential ranges. Average at most one image/s over a day."""
    start = time.monotonic()
    names = listing(day, "b", connection)
    count = 0
    failed = []
    for name in names:
        tag = name[:-4]
        if (STORE / "cut" / (tag + ".npz")).exists() or (STORE / "outside" / (tag + ".hdr")).exists():
            continue
        try:
            crop(name, connection)
            count += 1
            if count % 12 == 0:
                print(day, "checked", count, "new files", flush=True)
        except (OSError, RuntimeError, ValueError, KeyError, http.client.HTTPException) as ex:
            failed.append(name)
            print("Failed", name, str(ex)[:150], flush=True)
            connection.close()
    connection.close()
    # The archive closes idle connections quickly. Pace after the day of
    # sequential reads so a pause does not require a handshake on every file.
    elapsed = time.monotonic() - start
    if count > elapsed:
        time.sleep(count - elapsed)
    print(day, "fetched", count, "of", len(names), flush=True)
    if failed:
        raise RuntimeError(f"{len(failed)} failed requests")


def behind_connection():
    return http.client.HTTPSConnection(urllib.parse.urlsplit(SSC).netloc, timeout=180)


def fetch_frame(file):
    if file.endswith("B.fts"):
        # Reuse the same connection for the two small ranges of one image.
        conn = http.client.HTTPSConnection(urllib.parse.urlsplit(SSC).netloc, timeout=45)
        try:
            return crop(file, conn)
        finally:
            conn.close()
    return crop(file)


def crop(file, connection=None):
    dest = STORE / "cut" / (file[:-4] + ".npz")
    if dest.exists():
        return "cached"
    if (STORE / "outside" / (file[:-4] + ".hdr")).exists():
        return "outside"
    h = header(file, connection)
    limits = region(h)
    if limits is None:
        save(STORE / "outside" / (file[:-4] + ".hdr"), h.tostring().encode("ascii"))
        return "outside"
    x0, x1, y0, y1 = limits
    meta = h.tostring()
    offset = len(meta)
    raw = piece(file, offset + 4096 * y0, offset + 4096 * y1, connection)
    image = np.frombuffer(raw, dtype=">i4").reshape(y1 - y0, 1024)[:, x0:x1]
    dest.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.NamedTemporaryFile(dir=dest.parent) as tmp:
        np.savez_compressed(tmp, header=meta.encode("ascii"), bounds=limits, image=image)
        tmp.flush()
        dest.hardlink_to(tmp.name)
    return "saved"


def near():
    path = STORE / "gaia-near.csv"
    if not path.exists():
        query = f"SELECT source_id,ra,dec,pmra,pmdec,parallax,phot_g_mean_mag,bp_rp FROM gaiadr4.gaia_source WHERE 1=CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',{RA},{DEC},1.25)) AND phot_g_mean_mag<15.0 ORDER BY phot_g_mean_mag"
        save(path, rows(query))


def position(side, year):
    path = STORE / f"{side}{year}-vectors.txt"
    code = {"a": "-234", "b": "-235"}[side]
    if not path.exists():
        data = get(
            JPL,
            format="text",
            COMMAND=f"'{code}'",
            CENTER="'500@0'",
            EPHEM_TYPE="VECTORS",
            VEC_TABLE="1",
            REF_PLANE="FRAME",
            OUT_UNITS="KM-S",
            CSV_FORMAT="YES",
            START_TIME=f"'{year - 1}-12-30'",
            STOP_TIME=f"'{year + 1}-01-03'",
            STEP_SIZE="'12 h'",
        )
        if b"$$SOE" not in data or b"$$EOE" not in data or b"STEREO" not in data:
            raise ValueError(data[:320])
        save(path, data)
    return path


def fetch(side, first, n, step=1, inspect=False):
    near()
    days = [date.fromisoformat(first) + timedelta(days=i) for i in range(n)]
    if not inspect:
        for year in sorted({d.year for d in days}):
            position(side, year)
    names = []
    for d in days:
        keys = listing(d.strftime("%Y%m%d"), side)
        if inspect and keys:
            h = header(keys[len(keys) // 2])
            print(h["OBSRVTRY"], h["DATE-AVG"], h["N_IMAGES"], projection(h).round(1), flush=True)
        else:
            names.extend(keys[::step])
    errors = []
    stats: dict[str, int] = {}
    with ThreadPoolExecutor(max_workers=2) as pool:
        tasks = {pool.submit(fetch_frame, file): file for file in names}
        for i, task in enumerate(as_completed(tasks), 1):
            try:
                key = task.result()
            except (OSError, RuntimeError, ValueError, KeyError, http.client.HTTPException) as e:
                errors.append((tasks[task], str(e)))
                print("Failed", tasks[task], str(e)[:180], flush=True)
                key = "error"
            stats[key] = stats.get(key, 0) + 1
            if i % 24 == 0 or i == len(names):
                print(f"{i}/{len(names)}", stats, flush=True)
    if errors:
        raise RuntimeError(f"{len(errors)} failed requests")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("spacecraft", choices=["a", "b"])
    p.add_argument("first")
    p.add_argument("days", type=int)
    p.add_argument("--step", type=int, default=1)
    p.add_argument("--inspect", action="store_true")
    a = p.parse_args()
    fetch(a.spacecraft, a.first, a.days, a.step, a.inspect)
