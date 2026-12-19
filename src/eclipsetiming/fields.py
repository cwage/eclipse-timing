"""Keep representative individual images and fitted maps of the disappearing light."""

import numpy as np
import pandas as pd
from astropy.io import fits

from .core import DERIVED, cutout, table, targets, write_csv
from .tess import centroid, extract, measure

# A modern cadence and an active chip in each field. HD 108526 uses S64 to avoid the gap.
SECTORS = {360951739: 100, 289095474: 86, 350100733: 72, 135422623: 64}


def main():
    store, rows = {}, []
    stars = targets()
    loc = table("localization", DERIVED)
    for tic, sector in SECTORS.items():
        header = fits.getheader(cutout(tic, sector), 2)
        if (header["NAXIS1"], header["NAXIS2"]) != (13, 13):
            raise ValueError("Expected 13 by 13 detector stamps")
        o = stars.loc[tic]
        info, data = extract(tic, sector, o)
        if data is None:
            raise ValueError("No data")
        t = data.t[data.use[:, 0]]
        f = data.flux[data.use[:, 0], 0]
        pix = data.pixels[data.use[:, 0]]
        phase = (t - o.epoch_btjd) / o.inner_days
        candidates = np.flatnonzero(abs((phase % 1) - 0.25) < 0.015)
        # First qualifying exposure nearest the middle in time, outside eclipse.
        idx = candidates[np.argmin(abs(t[candidates] - np.median(t)))]
        store[f"t{tic}_single"] = pix[idx]
        pools: dict[float, list] = {0.0: [], 0.5: []}
        for obs, i, weights in measure(o, t, f, np.median(np.diff(t))):
            pools[obs["cycle"] % 1].append(np.tensordot(weights, pix[i], axes=(0, 0)))
        meta = dict(
            tic=tic,
            sector=sector,
            x=data.x,
            y=data.y,
            btjd=t[idx],
            clock_phase=phase[idx] % 1,
            exposure_s=info["cadence_s"],
        )
        for kind, event in [("deep", 0.0), ("shallow", 0.5)]:
            image = np.nanmedian(pools[event], axis=0)
            ref = loc[(loc.tic == tic) & (loc.sector == sector) & (loc.phase == event)].iloc[0]
            shift = centroid(image) - np.array([data.x, data.y])
            if not np.allclose(shift, [ref.dx_pix, ref.dy_pix], atol=1.0e-8):
                raise ValueError("Mismatch with full-field localization")
            store[f"t{tic}_{kind}"] = image
            meta[kind + "_n"] = len(pools[event])
            meta[kind + "_arcsec"] = ref.offset_arcsec
        rows.append(meta)
        print(tic, sector, t[idx], len(pools[0.0]), len(pools[0.5]))
    write_csv(pd.DataFrame(rows), DERIVED / "stamps.csv")
    file = DERIVED / "stamps.npz"
    if not file.exists():
        with file.open("xb") as stream:
            np.savez_compressed(stream, **store)
    else:
        with np.load(file, allow_pickle=False) as archive:
            for key, view in store.items():
                if not np.array_equal(view, archive[key], equal_nan=True):
                    raise ValueError(key)


if __name__ == "__main__":
    main()
