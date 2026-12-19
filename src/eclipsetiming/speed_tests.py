"""Repeat the interval estimate in two independent reductions of the same exposures and with injected signals."""

import argparse
from pathlib import Path

import numpy as np
import pandas as pd

from .core import DERIVED, PRIMARY, RESULTS, table, targets, write_csv
from .speed import measure
from .tess import measure as fit_events


def comparison(o, sectors, kind, sp, qlp):
    rows = []
    for sec in sectors:
        key = f"t{o.name}_s{sec}"
        # Fill the later two visits of TIC 360951739 with recalculated QLP.
        if key + "_ffi" in sp.files:
            block = sp[key + "_ffi"]
            t = block[:, 0]
            f = block[:, 1 if kind == "sap" else 2]
        else:
            if o.name != PRIMARY[0] or sec not in (93, 100):
                raise ValueError("Unexpected missing TESS-SPOC")
            q = qlp[key]
            good = q[:, 5] == 1
            t = q[good, 4]
            f = q[good, 6 if kind == "sap" else 7]
        mask = np.isfinite(f) & (abs(f / np.nanmedian(f) - 1) < 0.25)
        for obs, _, _ in fit_events(o, t[mask], f[mask], np.median(np.diff(t[mask]))):
            rows.append(dict(tic=o.name, sector=sec, **obs))
    return pd.DataFrame(rows)


def analyze(folder):
    stars = targets()
    base = table("events", DERIVED)
    injected = table("artificial-events", folder)
    scales = table("velocity-timing", folder).query("kind=='deep'").set_index("tic")
    wave = table("variation-retimed", folder)
    output = []
    details = []
    with (
        np.load(DERIVED / "pipeline.npz", allow_pickle=False) as sp,
        np.load(DERIVED / "qlp.npz", allow_pickle=False) as qlp,
    ):
        for tic in PRIMARY:
            o = stars.loc[tic]
            sectors = base[base.tic == tic].sector.unique()
            scale = scales.loc[tic, "scale"]
            samples = [
                (f"pipeline_{name}", comparison(o, sectors, name, sp, qlp)) for name in ("sap", "pdcsap")
            ]
            samples.extend(
                (f"wave_removed_{name}", frame) for name, frame in wave[wave.tic == tic].groupby("kind")
            )
            for name, obs in samples:
                for half, kind in [(0.0, "deep"), (0.5, "shallow")]:
                    rows, d = measure(o, obs[obs.cycle % 1 == half], scale, kind, name)
                    output.extend(rows)
                    details.append(d)
            for (quarter, sign), frame in injected[injected.tic == tic].groupby(["quarter", "sign"]):
                truth = scales.loc[tic, "free_scale"] * sign
                rows, d = measure(o, frame, scale, "artificial", f"shift_{quarter}_sign_{sign}")
                output.extend([row | dict(truth=truth) for row in rows])
                details.append(d)
    data = pd.DataFrame(output)
    print(
        data.loc[
            data.method == "med",
            ["tic", "source", "kind", "truth", "sectors", "local_scale", "constant_kms", "timing_kms"],
        ]
        .round(3)
        .to_string(index=False)
    )
    write_csv(data, folder / "speed-checks.csv")
    write_csv(pd.concat(details, ignore_index=True), folder / "speed-details.csv")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=RESULTS)
    analyze(parser.parse_args().out)
