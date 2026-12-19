"""Prepare spectroscopic templates from the public high resolution PHOENIX library."""

import argparse
import io

import numpy as np
from astropy.io import fits
from scipy.ndimage import gaussian_filter1d

from .core import DERIVED, C
from .fetch import get, save
from .hi_archive import save_arrays
from .hi_other import OLDER

ROOT = "https://phoenix.astro.physik.uni-goettingen.de/data/HiResFITS/"
VERSION = "PHOENIX-ACES-AGSS-COND-2011"
BANDS = {"B": (4850, 5440), "R": (6200, 6900), "G": (8360, 8820), "H": (3800, 4160)}
GRID = [
    (3500, 5.0),
    (3800, 4.5),
    (4200, 4.5),
    (4700, 4.5),
    (5200, 4.5),
    (5700, 4.0),
    (6000, 4.0),
    (6500, 4.0),
]
STEP = 2.0  # km/s


def resources():
    yield "wave", f"WAVE_{VERSION}.fits", None
    for z in (0.0, 0.5):
        label = "-0.0" if z == 0.0 else "%2B0.5"
        for t, g in GRID:
            name = f"lte{t:05d}-{g:.2f}{label}.{VERSION}-HiRes.fits"
            yield f"t{t}z{int(z * 10)}", f"{VERSION}/Z{label}/{name}", (t, g, z)


def validate(blob, pars):
    head = fits.Header.fromfile(io.BytesIO(blob))
    if head["NAXIS"] != 1 or head["NAXIS1"] != 1569128:
        raise ValueError("Expected a one-dimensional numeric vector")
    if pars is None:
        if head["UNIT"] != "Angstrom" or head["BITPIX"] != -64:
            raise ValueError("Incorrect wavelength axis")
    elif (
        head["BITPIX"] != -32
        or tuple(head[k] for k in ("PHXTEFF", "PHXLOGG", "PHXM_H")) != pars
        or head["PHXALPHA"] != 0.0
    ):
        raise ValueError("Incorrect model atmosphere")
    if len(blob) % 2880 or len(blob) < head["NAXIS1"] * abs(head["BITPIX"]) // 8:
        raise ValueError("Short PHOENIX download")


def fetch():
    for key, path, params in resources():
        dest = OLDER / f"phx-{key}.fits"
        if not dest.exists():
            raw = get(ROOT + path)
            validate(raw, params)
            save(dest, raw)
        else:
            validate(dest.read_bytes(), params)


def sample_templates(specs):
    out = {}
    x = None
    for key, _, params in specs:
        dest = OLDER / f"phx-{key}.fits"
        validate(dest.read_bytes(), params)
        data = fits.getdata(dest, 0)
        if not np.isfinite(data).all():
            raise ValueError("Missing template samples")
        if params is None:
            if not (np.diff(data) > 0).all():
                raise ValueError("Expected increasing wavelengths")
            x = C * np.log(data)
            for arm, (lo, hi) in BANDS.items():
                out[arm + "_v"] = np.arange(C * np.log(lo), C * np.log(hi), STEP)
        else:
            if x is None:
                raise ValueError("No wavelengths")
            for arm, (lo, hi) in BANDS.items():
                start, end = np.searchsorted(x, C * np.log([lo - 1, hi + 1]))
                sample = x[start:end]
                # Smooth over one grid interval before resampling to avoid aliasing.
                dv = np.median(np.diff(sample))
                y = gaussian_filter1d(data[start:end].astype(float), STEP / dv)
                if np.min(y) <= 0 or not 0.3 < dv < 1.5:
                    raise ValueError("Unexpected flux or wavelength step")
                out[f"{arm}_{key}"] = np.interp(out[arm + "_v"], sample, y).astype("<f4")
    return out


def build():
    out = sample_templates(resources())
    for name, arms in [("mrs", "BR"), ("rvs", "GH")]:
        save_arrays(
            DERIVED / f"hi-{name}-templates.npz", **{k: v for k, v in out.items() if k[0] in arms}
        )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--fetch", action="store_true")
    if p.parse_args().fetch:
        fetch()
    else:
        build()
