"""Refine the light-fraction grid for combined colour and eclipse checks."""

import argparse
from pathlib import Path

import numpy as np
import pandas as pd

from .core import PRIMARY, RESULTS, table, write_csv
from .hi_chord import Disk, get, params, solve


def run(out):
    models = table("hi-chord-models", RESULTS)
    rows = []
    for tic in PRIMARY:
        grid = Disk(get(tic))
        base = models[(models.tic == tic) & (models.variant == "angle")].set_index("dilution")
        steps = (
            np.arange(0, 76, 5)
            if tic == PRIMARY[0]
            else np.r_[np.arange(0, 61, 5), np.arange(62, 91, 2)]
        )
        levels = np.union1d(base.index.to_numpy(), steps / 100.0)
        last = None
        for f in levels:
            if f in base.index:
                r = base.loc[f].to_dict()
                r["dilution"] = f
                p = params(base.loc[f])
            else:
                seeds = [last]
                upper = base.index[base.index > f]
                if len(upper):
                    seeds.append(params(base.loc[min(upper)]))
                r, p = solve(grid, f, starts=seeds)
            last = p
            print(
                tic,
                f,
                np.round([r[k] for k in ["k", "brightness", "r1_sun", "rms_ppm"]], 4),
                r["boundary"],
                flush=True,
            )
            rows.append(r)
    write_csv(pd.DataFrame(rows), out / "hi-dilution.csv")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out", type=Path, default=RESULTS)
    run(p.parse_args().out)
