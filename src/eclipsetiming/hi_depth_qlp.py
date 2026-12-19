"""Archive aperture metadata and independently re-extract fixed square masks."""

import numpy as np
import pandas as pd
from astropy.io import fits

from .core import DERIVED, PRIMARY, RAW, cutout, table, targets, write_csv
from .hi_archive import save_arrays
from .tess import extract

EXTRA = {"qsmall": "DET_FLUX_SML", "qlarge": "DET_FLUX_LAG", "qsys": "SYS_RM_FLUX"}
SQUARE = ("box1", "box3", "box5")


def masks(x, y):
    row, col = np.indices((13, 13))
    d = np.maximum(abs(col - round(x)), abs(row - round(y)))
    return [d <= r for r in range(3)]


def run():
    q = table("qlp-index", DERIVED)
    arrays = {}
    info = []
    with (
        np.load(DERIVED / "qlp.npz", allow_pickle=False) as stored,
        np.load(DERIVED / "curves.npz", allow_pickle=False) as reference,
    ):
        for a in table("hi-depth-sectors", DERIVED).itertuples():
            p = cutout(a.tic, a.sector)
            h = fits.getheader(p, 2)
            if (
                a.tic not in PRIMARY
                or (h["NAXIS1"], h["NAXIS2"]) != (13, 13)
                or fits.getheader(p, 1)["TDIM5"] != "(13, 13)"
            ):
                raise ValueError("Unexpected TESS stamp size")
            meta, cube = extract(a.tic, a.sector, targets().loc[a.tic])
            if cube is None or meta["status"] != "used":
                raise ValueError("Invalid sector")
            take = cube.use[:, 0]
            raw = cube.pixels[take]
            boxes = masks(cube.x, cube.y)
            values = np.column_stack([raw[:, b].sum(axis=1) for b in boxes])
            if not np.array_equal(reference[a.key][:, 0], cube.t[take]):
                raise ValueError("Square extraction times")
            if not np.isfinite(values).all() or [int(b.sum()) for b in boxes] != [1, 9, 25]:
                raise ValueError("Incomplete 5 by 5 patch")
            arrays[a.key] = values
            del raw, cube
            selected = q[(q.tic == a.tic) & (q.sector == a.sector)]
            if selected.empty:
                continue
            file = selected.uri.item().split("/")[-1]
            with fits.open(RAW / file) as hd:
                head = hd[1].header
                if hd[1].header["XTENSION"] != "BINTABLE":
                    raise ValueError("Expected QLP photometry table")
                d = hd[1].data
                if not np.array_equal(d["CADENCENO"], stored[a.key][:, 0]):
                    raise ValueError("QLP row alignment")
                arrays[a.key + "_qlp"] = np.column_stack([d[v] for v in EXTRA.values()]).astype(float)
                info.append(
                    dict(
                        tic=a.tic,
                        sector=a.sector,
                        file=file,
                        best=head["BESTAP"],
                        small=head["SMALLAP"],
                        large=head["LARGEAP"],
                        method=head.get("DETMET", ""),
                        tessmag=hd[0].header["TESSMAG"],
                        x=np.nanmedian(d["SAP_X"]),
                        y=np.nanmedian(d["SAP_Y"]),
                        background=np.nanmedian(d["SAP_BKG"]),
                    )
                )
            print(a.key, info[-1]["best"], flush=True)
    write_csv(pd.DataFrame(info), DERIVED / "hi-depth-qlp.csv")
    save_arrays(DERIVED / "hi-depth-other.npz", **arrays)


if __name__ == "__main__":
    run()
