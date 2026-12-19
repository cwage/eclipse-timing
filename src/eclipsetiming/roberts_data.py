"""Read the early TESS-SPOC products for a one-star check of the Roberts v2 timings."""

import argparse
import io
from pathlib import Path

import numpy as np
import pandas as pd
from astropy.io import fits

from .core import DERIVED, RAW, write_csv
from .fetch import get, save
from .qlp import TIC, check_archive
from .spoc import BUCKET

SECTORS = (13, 27, 39, 66, 67)


def products():
    t = f"{TIC:016d}"
    d = "/".join(t[i : i + 4] for i in range(0, 16, 4))
    for sec in SECTORS:
        s = f"s{sec:04d}"
        filename = f"hlsp_tess-spoc_tess_phot_{t}-{s}_tess_v1_lc.fits"
        sub = f"tess-spoc/{s}/target/{d}/{filename}"
        yield sec, RAW / filename, sub


def fetch():
    for sec, path, sub in products():
        if path.exists():
            continue
        try:
            data = get(f"{BUCKET}mast/hlsp/{sub}")
        except RuntimeError:
            data = get(f"https://archive.stsci.edu/hlsps/{sub}")
        h = fits.getheader(io.BytesIO(data))
        if (int(h["TICID"]), int(h["SECTOR"])) != (TIC, sec):
            raise ValueError(path)
        save(path, data)
        print(sec, path.name, len(data), flush=True)


def checksum(block):
    """Direct FITS 1's complement test including padding, even without a DATASUM card."""
    total = int(np.frombuffer(block, dtype=">u4").sum(dtype="uint64"))
    while total > 0xFFFFFFFF:
        total = (total & 0xFFFFFFFF) + (total >> 32)
    return total == 0xFFFFFFFF


def prepare(folder):
    curves = {}
    index = []
    for sec, path, sub in products():
        raw = path.read_bytes()
        with fits.open(io.BytesIO(raw)) as hd:
            for hdu in hd:
                info = hdu.fileinfo()
                block = raw[info["hdrLoc"] : info["datLoc"] + info["datSpan"]]
                if "CHECKSUM" not in hdu.header or not checksum(block):
                    raise ValueError(f"{path} {hdu.name} FITS checksum failed")
            if (int(hd[0].header["TICID"]), int(hd[0].header["SECTOR"])) != (TIC, sec):
                raise ValueError(path)
            d = hd[1].data
            good = (d["QUALITY"] == 0) & np.isfinite(d["TIME"]) & np.isfinite(d["PDCSAP_FLUX"])
            tt = d["TIME"][good].astype(float)
            if not (np.diff(tt) > 0).all():
                raise ValueError("Unexpected SPOC time sequence")
            curves[f"s{sec}"] = np.column_stack([tt, d["PDCSAP_FLUX"][good], d["SAP_FLUX"][good]])
            index.append(
                dict(tic=TIC, sector=sec, n=len(tt), mean_btjd=tt.mean(), uri=f"mast/hlsp/{sub}")
            )
    check_archive(folder / "roberts-ffi.npz", curves)
    write_csv(pd.DataFrame(index), folder / "roberts-ffi.csv")
    print(pd.DataFrame(index).drop(columns=["uri"]).to_string(index=False))


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--fetch", action="store_true")
    p.add_argument("--out", type=Path, default=DERIVED)
    a = p.parse_args()
    if a.fetch:
        fetch()
    else:
        prepare(a.out)
