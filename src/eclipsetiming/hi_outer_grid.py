"""Additional atmospheres for fitting the cold companion and the hot tertiary."""

import argparse

from .core import DERIVED
from .fetch import get, save
from .hi_archive import save_arrays
from .hi_mrs_models import ROOT, VERSION, resources, sample_templates, validate
from .hi_other import OLDER
from .hi_sed import bins_from_models


def extension():
    yield next(resources())
    for z in (0.0, -0.5, 0.5):
        label = {0.0: "-0.0", -0.5: "-0.5", 0.5: "%2B0.5"}[z]
        for t in (2800, 3000, 3300, 3500, 9600, 10000, 10800):
            if t == 3500 and z != -0.5:
                continue
            g = 5.0 if t < 4000 else 4.0
            name = f"lte{t:05d}-{g:.2f}{label}.{VERSION}-HiRes.fits"
            yield f"t{t}g{int(g * 10)}z{int(z * 10)}", f"{VERSION}/Z{label}/{name}", (t, g, z)


def retrieve():
    for key, path, pars in extension():
        dest = OLDER / f"phx-{key}.fits"
        if not dest.exists():
            blob = get(ROOT + path)
            validate(blob, pars)
            save(dest, blob)
            print(key, len(blob), flush=True)
        else:
            validate(dest.read_bytes(), pars)


def prepare():
    out = sample_templates(extension())
    save_arrays(DERIVED / "hi-outer-spectra.npz", **{k: v for k, v in out.items() if k[0] in "BRG"})
    save_arrays(DERIVED / "hi-outer-surfaces.npz", **bins_from_models(extension()))


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--fetch", action="store_true")
    if p.parse_args().fetch:
        retrieve()
    else:
        prepare()
