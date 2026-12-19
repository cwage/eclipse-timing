"""Remeasure smaller and larger TESS apertures using exactly the reference cadences."""

import numpy as np
import pandas as pd
from astropy.io import fits

from .core import DERIVED, PRIMARY, RAW, cutout, table, targets, write_csv
from .hi_archive import save_arrays
from .tess import extract


def run():
    targets_by_id = targets()
    data = {}
    rows = []
    pipes = table("pipeline-index", DERIVED)
    visits = table("visits", DERIVED)
    with np.load(DERIVED / "curves.npz", allow_pickle=False) as original:
        for r in visits[(visits.status == "used") & visits.tic.isin(PRIMARY)].itertuples():
            tic, s = r.tic, r.sector
            path = cutout(tic, s)
            h = fits.getheader(path, 2)
            h1 = fits.getheader(path, 1)
            if [h.get(k) for k in ["NAXIS", "NAXIS1", "NAXIS2"]] != [2, 13, 13] or h1[
                "TDIM5"
            ] != "(13, 13)":
                raise ValueError("Expected 13 by 13 TESS cutouts")
            info, cube = extract(tic, s, targets_by_id.loc[tic])
            if cube is None or info["camera"] != r.camera or info["ccd"] != r.ccd:
                raise ValueError("TESS field changed")
            take = cube.use[:, 0]
            key = f"t{tic}_s{s}"
            if not np.array_equal(
                original[key][:, :2], np.column_stack([cube.t[take], cube.flux[take, 0]])
            ):
                raise ValueError("Reference series changed")
            alt = np.where(cube.use, cube.flux, np.nan)[take, 1:]
            data[key] = alt
            d = pipes[(pipes.tic == tic) & (pipes.sector == s) & (pipes.kind == "ffi")].dropna(
                subset=["key"]
            )
            crowd = fraction = np.nan
            if len(d):
                header = fits.getheader(RAW / d.key.item().split("/")[-1], 1)
                crowd = header["CROWDSAP"]
                fraction = header["FLFRCSAP"]
                if not (0 < crowd <= 1 and 0 < fraction <= 1):
                    raise ValueError("Unexpected SPOC fractions")
            rows.append(
                dict(
                    tic=tic,
                    sector=s,
                    key=key,
                    camera=r.camera,
                    ccd=r.ccd,
                    dt_s=r.cadence_s,
                    x=r.x,
                    y=r.y,
                    n=len(alt),
                    same=np.isfinite(alt).all(axis=1).sum(),
                    small_median=np.nanmedian(alt[:, 0]),
                    medium_median=np.median(cube.flux[take, 0]),
                    large_median=np.nanmedian(alt[:, 1]),
                    crowdsap=crowd,
                    flfrcsap=fraction,
                )
            )
            del cube
            print(key, len(alt), flush=True)
    write_csv(pd.DataFrame(rows), DERIVED / "hi-depth-sectors.csv")
    save_arrays(DERIVED / "hi-depth-apertures.npz", **data)


if __name__ == "__main__":
    run()
