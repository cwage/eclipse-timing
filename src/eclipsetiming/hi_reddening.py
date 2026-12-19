"""Integrate the mean dust density from 69 pc and evaluate nearby ZGR sight lines."""

import numpy as np
import pandas as pd
from astropy.coordinates import SkyCoord
from scipy.integrate import cumulative_trapezoid
from scipy.ndimage import map_coordinates

from .core import DERIVED, table, targets, write_csv
from .hi_dust import CURVE_FILE, HALF, NPLANE, PER_CHUNK, centres, header, location


def patches(h):
    coords = centres(h)
    block_size = h["NAXIS1"] * h["NAXIS2"] * 4
    expected = (len(targets()), PER_CHUNK, 2 * HALF + 1, 2 * HALF + 1)
    for first in range(0, NPLANE, PER_CHUNK):
        with np.load(location(first), allow_pickle=False) as z:
            if (
                not np.array_equal(z["tic"], targets().index)
                or not np.allclose(np.stack([z["x"], z["y"]]), coords, atol=1e-7, rtol=0)
                or z["offset"].item() != 5760 + block_size * first
                or z["size"].item() != block_size * PER_CHUNK
                or len(z["sha256"].item()) != 64
                or z["values"].shape != expected
            ):
                raise ValueError("Wrong dust grid origin, size or order")
            yield z["values"].astype(float)


def cumulative(density):
    if not np.all(np.isfinite(density)) or density.min() < 0:
        raise ValueError("Invalid dust density")
    return cumulative_trapezoid(density, dx=1.0, axis=0, initial=0)


def sample(cube, distance, y, x):
    """Axis order is radius, latitude, longitude. Return NaN outside the patch."""
    grid = np.stack(np.broadcast_arrays(np.atleast_1d(distance) - 69, y, x))
    return map_coordinates(cube, grid, order=1, cval=np.nan, mode="constant")


def offsets(sky, h):
    gx = sky.l.wrap_at("180d").degree / h["CDELT1"] + h["CRPIX1"] - 1
    gy = sky.b.degree / h["CDELT2"] + h["CRPIX2"] - 1
    return gx, gy


def process(h, density, catalogue):
    xs, ys = centres(h)
    distance = 69 + np.arange(density.shape[1])
    profiles = []
    comparisons = []
    for index, (tic, o) in enumerate(targets().iterrows()):
        cube = cumulative(density[index])
        x0, y0 = round(xs[index]) - HALF, round(ys[index]) - HALF
        x, y = xs[index] - x0, ys[index] - y0
        centre = sample(cube, distance, y, x)
        gy, gx = np.mgrid[-2:3, -2:3]
        field = sample(cube, distance[:, None, None], y + gy, x + gx)
        lo, hi = np.quantile(field, [0.16, 0.84], axis=(1, 2))
        if not np.all(np.isfinite(field)):
            raise ValueError("Patch lacks 5 by 5 coverage")
        profiles.append(pd.DataFrame(dict(tic=tic, pc=distance, central=centre, q16=lo, q84=hi)))
        q = catalogue.loc[(catalogue.tic == tic) & catalogue.good & ~catalogue.target].copy()
        q = q.loc[((q.distance_pc < 69) & (q.sep_deg <= 3)) | (q.sep_deg <= 1)].copy()
        sky = SkyCoord(q.RA_ICRS.to_numpy(), q.DE_ICRS.to_numpy(), unit="deg").galactic
        ix, iy = offsets(sky, h)
        # Record only comparisons in the mapped volume, plus a separate nearby sample.
        s = q.distance_pc.to_numpy()
        near = s < 69
        dpc = 1000 / o.parallax
        q["near"] = near
        q["similar"] = (np.abs(s / dpc - 1) <= 0.15) & (q.sep_deg <= 1)
        q["map_e"] = sample(cube, s, iy - y0, ix - x0)
        q["map_at_target_pc"] = sample(cube, dpc, iy - y0, ix - x0)
        q.loc[near, "map_at_target_pc"] = np.nan
        q["central_e"] = sample(cube, s, y, x)
        q = q.loc[q.near | np.isfinite(q.map_e)].copy()
        if len(q[q.similar]) == 0:
            raise ValueError(f"No comparison at {tic}")
        comparisons.append(
            q[
                [
                    "tic",
                    "source_id",
                    "distance_pc",
                    "sep_deg",
                    "near",
                    "similar",
                    "Ext",
                    "e_Ext",
                    "map_e",
                    "map_at_target_pc",
                    "central_e",
                ]
            ]
        )
    return pd.concat(profiles, ignore_index=True), pd.concat(comparisons, ignore_index=True)


def law():
    curve = np.loadtxt(CURVE_FILE, skiprows=1)
    if (
        curve.shape != (66, 2)
        or not np.allclose(curve[:61, 0], np.arange(392.0, 993.0, 10))
        or not np.allclose(curve[61:64, 0], [1235.0, 1662.0, 2159.0])
        or np.min(curve[:, 1]) <= 0
    ):
        raise ValueError("Unexpected extinction law")
    write_csv(pd.DataFrame(curve, columns=["wave_nm", "mag_per_e"]), DERIVED / "hi-dust-law.csv")


def run():
    law()
    h = header(False)
    density = np.concatenate(list(patches(h)), axis=1)
    p, c = process(h, density, table("hi-zgr", DERIVED))
    write_csv(p, DERIVED / "hi-dust-profile.csv")
    write_csv(c, DERIVED / "hi-dust-comparison.csv")
    print(c.groupby("tic")[["near", "similar"]].sum())


if __name__ == "__main__":
    run()
