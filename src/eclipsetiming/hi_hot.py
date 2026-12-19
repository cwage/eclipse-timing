"""Extend the PHOENIX grid for the hotter stars, keeping the original reductions reproducible."""

import argparse

from .core import DERIVED
from .fetch import get, save
from .hi_archive import save_arrays
from .hi_mrs_models import ROOT, VERSION, resources, sample_templates, validate
from .hi_other import OLDER
from .hi_sed import bins_from_models
from .hi_sed_data import resources as extra


def grid():
    yield from resources()
    yield from extra()
    for z in (0.0, -0.5, 0.5):
        label = {0.0: "-0.0", -0.5: "-0.5", 0.5: "%2B0.5"}[z]
        chosen = [
            (t, 4.0)
            for t in (6200, 6400, 6600, 6800, 7000, 7200, 7400, 7600, 7800, 8000, 8400, 8800, 9200)
        ]
        if z == -0.5:
            chosen.extend([(t, 4.0) for t in (4800, 5200, 5500, 5700, 6000, 6500)])
            chosen.extend([(t, 4.5) for t in (3800, 4200, 4700, 5200)])
        for t, g in chosen:
            key = f"t{t}g{int(g * 10)}z{int(z * 10)}"
            name = f"lte{t:05d}-{g:.2f}{label}.{VERSION}-HiRes.fits"
            yield key, f"{VERSION}/Z{label}/{name}", (t, g, z)


def retrieve():
    for key, path, pars in grid():
        dest = OLDER / f"phx-{key}.fits"
        if not dest.is_file():
            raw = get(ROOT + path)
            validate(raw, pars)
            save(dest, raw)
        else:
            validate(dest.read_bytes(), pars)


def prepare():
    out = sample_templates(grid())
    save_arrays(DERIVED / "hi-hot-spectra.npz", **{k: v for k, v in out.items() if k[0] in "BRG"})
    bands = bins_from_models(grid())
    save_arrays(DERIVED / "hi-hot-surfaces.npz", **bands)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--fetch", action="store_true")
    if p.parse_args().fetch:
        retrieve()
    else:
        prepare()
