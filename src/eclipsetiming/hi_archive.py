"""Build the portable set of 9 × 9 photometric stamps from the HI-1 cutouts."""

import argparse
import io
from pathlib import Path

import numpy as np
import pandas as pd
from astropy.coordinates import get_body_barycentric
from astropy.io import fits
from astropy.time import Time

from .core import DERIVED, RESULTS, C, table, write_csv
from .hi_batch import dates, windows
from .hi_fetch import DEC, RA, STORE, region
from .hi_patches import STARS, Patches, collect
from .hi_phot import extract
from .hi_stars import Stamp, positions, run

PILOT = "20080708_000901_s4h1A"


def save_arrays(dest, **arrays):
    buf = io.BytesIO()
    np.savez_compressed(buf, **arrays)
    data = buf.getvalue()
    if dest.exists() and dest.read_bytes() == data:
        return
    with dest.open("xb") as f:
        f.write(data)


def header_delay(times, hae):
    """Cross-check the spacecraft projection with heliocentric ecliptic header positions."""
    tm = Time(times, format="isot", scale="utc").tdb
    sun = get_body_barycentric("sun", tm).xyz.to_value("km").T
    eps = np.deg2rad(23.43928)
    x, y, z = hae.T / 1000
    eq = np.column_stack([x, y * np.cos(eps) - z * np.sin(eps), y * np.sin(eps) + z * np.cos(eps)])
    a, d = np.deg2rad([RA, DEC])
    vec = np.array([np.cos(a) * np.cos(d), np.sin(a) * np.cos(d), np.sin(d)])
    return (eq + sun) @ vec / C


def listing(rec):
    names = []
    absent = []
    for date in dates(rec):
        path = STORE / (rec.side + date + ".txt")
        if not path.is_file():
            raise FileNotFoundError(f"Missing {path}")
        for name in path.read_text().splitlines():
            tag = Path(name).stem
            if (STORE / "cut" / (tag + ".npz")).exists():
                names.append(tag)
            else:
                off = STORE / "outside" / (tag + ".hdr")
                if not off.is_file() or region(fits.Header.fromstring(off.read_bytes())) is not None:
                    raise ValueError(f"Unaccounted HI frame {tag}")
                absent.append(tag)
    return names, absent


def exposure_table(rec, rows, absent):
    fields = []
    for name in rows.file:
        with np.load(STORE / "cut" / (name + ".npz"), allow_pickle=False) as z:
            h = fits.Header.fromstring(bytes(z["header"]))
        fields.append(
            [h["DATE-OBS"], h["DATE-END"], h["EXPCMD"], *[h["HAE" + a + "_OBS"] for a in "XYZ"]]
        )
    f = pd.DataFrame(fields, columns=["start", "stop", "subexp_s", "haex_m", "haey_m", "haez_m"])
    f["header_delay"] = header_delay(rows.utc.tolist(), f[["haex_m", "haey_m", "haez_m"]].to_numpy())
    f["jpl_delay"] = rows.delay
    f["file"] = rows.file
    f["status"] = rows.status
    s = Time(f.start.tolist(), format="isot", scale="utc")
    e = Time(f.stop.tolist(), format="isot", scale="utc")
    t = Time(rows.utc.tolist(), format="isot", scale="utc")
    f["span_s"] = (e - s).to_value("s")
    f["midpoint_error_s"] = (t - s).to_value("s") - 0.5 * f.span_s
    f["btjd"] = rows.btjd
    f.insert(0, "visit", rec.visit)
    if absent:
        extra = pd.DataFrame(dict(visit=rec.visit, file=absent, status="outside"))
        f = pd.concat([f, extra], ignore_index=True)
    return f


def pilot(rows, folder):
    """Keep a larger, single-exposure picture to show the field and the two neighbours."""
    d = Stamp.read(STORE / "cut" / (PILOT + ".npz"))
    rec = rows.loc[rows.file == PILOT].iloc[0]
    xy = positions(d, rec)
    reference = STORE / (PILOT + ".fts")
    if reference.is_file():
        h = fits.getheader(reference)
        if h["NAXIS1"] != 1024 or h["NAXIS2"] != 1024:
            raise ValueError("Unexpected pilot dimensions")
        x0, y0 = d.origin
        data = fits.getdata(reference)
        if not np.array_equal(d.image, data[y0 : y0 + 89, x0 : x0 + 145]):
            raise ValueError("HI-1 byte range differs from the complete image")
    save_arrays(folder / "hi-pilot.npz", image=d.image, xy=xy[STARS], frame=PILOT, utc=rec.utc)


def archive(rec, folder):
    names, absent = listing(rec)
    prefix = "hi-" + rec.visit
    run(rec.side, dates(rec), folder / (prefix + "-pos.csv"))
    rows = table(prefix + "-pos", folder)
    if sorted(rows.file) != sorted(names):
        raise ValueError(f"Missing HI-1 science frames for {rec.visit}")
    time = exposure_table(rec, rows, absent)
    write_csv(time, folder / (prefix + "-times.csv"))
    p = collect(rows)
    save_arrays(
        folder / (prefix + "-patches.npz"),
        names=rows.file.to_numpy(dtype=str),
        xy=p.xy,
        data=p.data,
        sky=p.sky,
        support=p.support,
    )
    if rec.visit == "A08":
        pilot(rows, folder)
    print(
        rec.visit,
        len(names),
        "frames",
        len(absent),
        "outside",
        np.isfinite(p.sub[:, 0]).all(axis=(1, 2)).sum(),
        "with target and sky",
        flush=True,
    )


def measure(rec, folder):
    p = Patches.load("hi-" + rec.visit, DERIVED)
    df = extract(p)
    df.insert(0, "visit", rec.visit)
    write_csv(df, folder / ("hi-" + rec.visit + "-flux.csv"))
    print(rec.visit, len(df), "measurements", df.flux.count(), "usable", flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("visits", nargs="*")
    parser.add_argument("--prepare", action="store_true")
    parser.add_argument("--out", type=Path)
    args = parser.parse_args()
    if args.prepare:
        folder = args.out or DERIVED
        write_csv(table("gaia-near", STORE).iloc[STARS].assign(star=STARS), folder / "hi-stars.csv")
    for rec in windows(args.visits):
        if args.prepare:
            archive(rec, args.out or DERIVED)
        else:
            measure(rec, args.out or RESULTS)


if __name__ == "__main__":
    main()
