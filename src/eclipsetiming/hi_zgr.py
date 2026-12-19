"""Compare target colours with Zhang, Green & Rix stars at nearby distances and angles."""

import argparse

import numpy as np
import pandas as pd
from astropy.coordinates import SkyCoord

from .core import DERIVED, targets, write_csv
from .fetch import get, save
from .hi_other import OLDER
from .infrared import API
from .prior import parse

CAT = "J/MNRAS/524/1855"
COLUMNS = "RA_ICRS DE_ICRS Teff e_Teff [Fe/H] e_[Fe/H] logg e_logg Ext e_Ext Plx e_Plx Quality Chi2 ConfTeff".split()


def records(raw):
    # Position descriptions say “Truncated Gaia DR3 ICRS”. Actual result
    # truncation, errors and warnings must still fail parsing.
    return parse(b"\n".join(line for line in raw.splitlines() if not line.startswith(b"#Column\t")), CAT)


def field(tic, o, foreground, download):
    rad = 3.0 if foreground else 1.0
    low = 14.45 if foreground else min(o.parallax * 0.5, 2.5)
    path = OLDER / f"zgr-{tic}-{'near' if foreground else 'field'}.tsv"
    if download and not path.exists():
        raw = get(
            API,
            post=False,
            **{
                "-source": CAT,
                "-out.all": "1",
                "-out.max": "12000",
                "-c": f"{o.ra} {o.dec}",
                "-c.rd": str(rad),
                "Plx": f">{low}",
            },
        )
        check = records(raw)
        if len(check) >= 12000:
            raise ValueError("Truncated VizieR cone")
        save(path, raw)
    rows = records(path.read_bytes())
    if not rows:
        if foreground:
            return pd.DataFrame()
        raise ValueError("No stars in field")
    d = pd.DataFrame(rows)
    d["source_id"] = d.GaiaDR3
    d["tic"] = tic
    for k in COLUMNS:
        d[k] = pd.to_numeric(d[k], errors="coerce")
    d["distance_pc"] = 1000 / d.Plx
    d["sep_deg"] = (
        SkyCoord(d.RA_ICRS, d.DE_ICRS, unit="deg").separation(SkyCoord(o.ra, o.dec, unit="deg")).degree
    )
    d["target"] = d.source_id.eq(o.source_id)
    d["good"] = d.Quality.eq(0) & (d.Plx > 10 * d.e_Plx) & np.isfinite(d.Ext)
    if d.sep_deg.max() > rad + 0.001 or d.Plx.min() < low - 0.001 or d.source_id.duplicated().any():
        raise ValueError("VizieR cone selection")
    return d[["tic", "source_id", "target", "good", "sep_deg", "distance_pc", *COLUMNS]]


def run(download):
    frames = []
    for foreground in [False, True]:
        for tic, o in targets().iterrows():
            d = field(tic, o, foreground, download)
            print(tic, foreground, len(d), flush=True)
            if len(d):
                frames.append(d)
    if not download:
        all_rows = pd.concat(frames, ignore_index=True).drop_duplicates(["tic", "source_id"])
        if all_rows.target.sum() != 4:
            raise ValueError("Not all target stars found")
        print(all_rows[all_rows.target].round(3).to_string(index=False))
        write_csv(all_rows, DERIVED / "hi-zgr.csv")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--fetch", action="store_true")
    run(p.parse_args().fetch)
