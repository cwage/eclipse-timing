"""Collect small target and control images with a temporal sky estimate in detector space."""

import argparse
import warnings
from dataclasses import dataclass

import numpy as np
import pandas as pd

from .core import table
from .hi_fetch import SOURCE, STORE
from .hi_stars import WORK, Stamp, positions

# Row indices in the immutable G-ordered catalogue. Target, its two
# brightest neighbours, other stars for the PSF, then comparison stars.
STARS = np.array([41, 3, 9, 0, 12, 16, 25, 29, 39, 45, 51, 57, 63])
R = 4
SIZE = 2 * R + 1
V, U = np.mgrid[-R : R + 1, -R : R + 1]


@dataclass
class Patches:
    index: pd.DataFrame
    xy: np.ndarray
    data: np.ndarray
    sky: np.ndarray
    support: np.ndarray

    @property
    def rel(self):
        return self.xy - np.rint(self.xy)

    @property
    def sub(self):
        return self.data - self.sky

    @classmethod
    def load(cls, name, folder=WORK):
        rows = table(name + "-pos", folder)
        with np.load(folder / (name + "-patches.npz"), allow_pickle=False) as z:
            if not np.array_equal(rows.file.to_numpy(), z["names"]):
                raise ValueError("Changed HI visit order")
            expected = (len(rows), len(STARS), SIZE, SIZE)
            for key in ("data", "sky", "support"):
                if z[key].shape != expected:
                    raise ValueError("Changed HI patch dimensions")
            return cls(rows, z["xy"], z["data"], z["sky"], z["support"])


def sky_patches(images, origin, centres, good, times, gap=0.07, extent=0.59):
    """A star moves at ~1.5 pixels per step. Leave a gap of two steps at the source.

    Use a median in identical detector pixels in the adjacent 14 hours
    on either side, omitting missing, off-chip and flagged samples.
    """
    n = len(images)
    nstars = centres.shape[1]
    value = np.full((n, nstars, SIZE, SIZE), np.nan, dtype=np.float32)
    sky = value.copy()
    support = np.zeros_like(value, dtype=np.uint8)
    for j in np.flatnonzero(good):
        dt = abs(times - times[j])
        k = np.flatnonzero((dt > gap) & (dt <= extent) & good)
        if len(k) < 8:
            continue
        idx = np.r_[j, k]
        delta = centres[j] - origin[idx, None, :]
        x = delta[:, :, 0, None, None] + U
        y = delta[:, :, 1, None, None] + V
        valid = (x >= 0) & (x < images.shape[2]) & (y >= 0) & (y < images.shape[1])
        z = images[
            idx[:, None, None, None], y.clip(0, images.shape[1] - 1), x.clip(0, images.shape[2] - 1)
        ]
        z[~valid] = np.nan
        value[j] = z[0]
        support[j] = np.sum(np.isfinite(z[1:]), axis=0)
        with warnings.catch_warnings():
            warnings.filterwarnings("ignore", "All-NaN slice")
            sky[j] = np.nanmedian(z[1:], axis=0)
        sky[j][support[j] < 8] = np.nan
    return value, sky, support


def detector(rows):
    n = len(rows)
    origin = rows[["ox", "oy"]].to_numpy(dtype=int)
    full = np.full((n, 89, 145), np.nan, dtype=np.float32)
    xy = np.full((n, len(STARS), 2), np.nan)
    good = rows.status.to_numpy() == "ok"
    for j in np.flatnonzero(good):
        rec = rows.iloc[j]
        d = Stamp.read(STORE / "cut" / (rec.file + ".npz"))
        if d.cat.source_id.iloc[STARS[0]] != SOURCE or not np.array_equal(d.origin, origin[j]):
            raise ValueError("Changed HI-1 catalogue or crop")
        full[j, : d.image.shape[0], : d.image.shape[1]] = d.image
        xy[j] = positions(d, rec)[STARS] + origin[j]
    return full, origin, xy, good


def collect(rows):
    full, origin, xy, good = detector(rows)
    centres = np.rint(np.nan_to_num(xy)).astype(int)
    return Patches(rows, xy, *sky_patches(full, origin, centres, good, rows.btjd.to_numpy()))


def run(name):
    path = WORK / (name + "-patches.npz")
    if path.exists():
        Patches.load(name)
        return
    patches = collect(table(name + "-pos", WORK))
    with path.open("xb") as f:
        np.savez_compressed(
            f,
            names=patches.index.file.to_numpy(dtype=str),
            xy=patches.xy,
            data=patches.data,
            sky=patches.sky,
            support=patches.support,
        )
    print(
        name, "total", len(patches.index), "with sky", np.isfinite(patches.sub[:, 0]).all((1, 2)).sum()
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("names", nargs="+")
    for visit in parser.parse_args().names:
        run(visit)
