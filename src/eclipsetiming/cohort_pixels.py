"""Measure all comparison candidates on TESScut pixels with the TARS clocks fixed."""

import argparse
import hashlib
import json
from pathlib import Path

import numpy as np
import pandas as pd
from astropy.io import fits

from .core import DERIVED, RAW, RESULTS, cutout, table, write_csv
from .fetch import tess
from .tess import extract, localize, measure

HASH = "a5718b6001e9eadf7a54a2c53ccda743a01d12068338ed35649aa20a37bad581"


EXTRA = "2ec8345572d96f956558a2314b0aa791e2835615db165337d6bea62aab09849c"


def forecasts(prefix="cohort"):
    expected = {"cohort": HASH, "extra": EXTRA}[prefix]
    if hashlib.sha256((RESULTS / f"{prefix}-forecast.csv").read_bytes()).hexdigest() != expected:
        raise ValueError("The fixed forecasts changed")
    return table(prefix + "-forecast", RESULTS).set_index("tic")


def fetch(prefix="cohort"):
    for tic, o in forecasts(prefix).iterrows():
        chips = tess(tic, o)
        print(tic, sorted({int(c["sector"]) for c in chips}), flush=True)


def prepare(folder, stem="cohort"):
    visits, events, images, stamps = [], [], {}, []
    for tic, o in forecasts(stem).iterrows():
        chips = json.loads((RAW / f"sectors-{tic}.json").read_bytes())["results"]
        for sector in sorted({int(c["sector"]) for c in chips}):
            h = fits.getheader(cutout(tic, sector), 2)
            if (h["NAXIS1"], h["NAXIS2"]) != (13, 13):
                raise ValueError("Unexpected stamp shape")
            meta, data = extract(tic, sector, o)
            visits.append(meta)
            if data is None or meta["kept"] < 7:
                print(tic, sector, "unavailable", flush=True)
                continue
            good = data.use[:, 0]
            t = data.t[good]
            pix = data.pixels[good]
            target_flux = data.flux[good, 0]
            baseline = np.median(pix, axis=0)
            lost: dict[str, list] = {"deep": [], "shallow": []}
            for obs, ix, w in measure(o, t, target_flux, np.median(np.diff(t))):
                events.append(dict(tic=tic, sector=sector, **obs))
                key = "deep" if obs["cycle"] % 1 == 0 else "shallow"
                lost[key].append(np.tensordot(w, pix[ix], axes=(0, 0)))
            prefix = f"t{tic}_s{sector}"
            images[prefix + "_series"] = np.column_stack([t, target_flux, data.sky[good]])
            # Nearest to quadrature among exposures in the middle third of the run.
            q = (t - o.epoch_btjd) / o.inner_days
            ref = np.argmin(abs(q % 1 - 0.25) + (abs(t - np.median(t)) > np.ptp(t) / 6))
            images[prefix + "_field"] = pix[ref]
            for label, maps in lost.items():
                if not maps:
                    continue
                info = localize(data, maps, baseline)
                stamps.append(
                    dict(
                        tic=tic, sector=sector, kind=label, x=data.x, y=data.y, field_btjd=t[ref], **info
                    )
                )
                images[prefix + "_" + label] = np.nanmedian(maps, axis=0)
            print(tic, sector, "deep", len(lost["deep"]), "shallow", len(lost["shallow"]), flush=True)
    write_csv(pd.DataFrame(visits), folder / f"{stem}-visits.csv")
    write_csv(pd.DataFrame(events), folder / f"{stem}-events.csv")
    write_csv(pd.DataFrame(stamps), folder / f"{stem}-stamps.csv")
    path = folder / f"{stem}-pixels.npz"
    if not path.exists():
        with path.open("xb") as f:
            np.savez_compressed(f, allow_pickle=False, **images)
    else:
        with np.load(path, allow_pickle=False) as data:
            if set(data.files) != set(images) or any(
                not np.array_equal(data[k], v, equal_nan=True) for k, v in images.items()
            ):
                raise ValueError("Different comparison photometry")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--fetch", action="store_true")
    p.add_argument("--prepare", action="store_true")
    p.add_argument("--out", type=Path, default=DERIVED)
    p.add_argument("--extra", action="store_true")
    args = p.parse_args()
    label = "extra" if args.extra else "cohort"
    if args.fetch:
        fetch(label)
    if args.prepare:
        prepare(args.out, label)
