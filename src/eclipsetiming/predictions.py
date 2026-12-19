"""Freeze primary eclipse predictions using only the supplied TESS timing sample."""

import argparse
from pathlib import Path

import numpy as np
import pandas as pd
from astropy.time import Time

from .core import BJD0, DAY, DERIVED, RESULTS, table, targets, write_csv
from .orbit import design, solve, summaries


def fits(o, events):
    s = summaries(events, o.name)
    mat = design(o, s.cycle)
    y = s.offset.to_numpy()
    return solve(mat[:, :2], y), solve(mat, y)


def ephemerides(o, n, events):
    b0, b1 = fits(o, events)
    x = design(o, n)
    t0 = o.epoch_btjd + n * o.inner_days
    return pd.DataFrame(
        dict(
            tic=o.name,
            cycle=n,
            btjd_reference=t0,
            btjd_constant=t0 + x[:, :2] @ b0 / DAY,
            btjd_orbit=t0 + x @ b1 / DAY,
            shift_s=x @ b1 - x[:, :2] @ b0,
        )
    )


def historical(folder):
    events = table("events", DERIVED)
    out = []
    for tic in [135422623, 360951739]:
        o = targets().loc[tic]
        days = (
            Time(
                ["2006-05-01", "2008-08-01"] if tic == 135422623 else ["2000-01-01", "2011-01-01"],
                scale="tdb",
            ).jd
            - BJD0
        )
        n = np.arange(*np.rint((days - o.epoch_btjd) / o.inner_days).astype(int))
        out.append(ephemerides(o, n, events))
        print(tic, fits(o, events))
    write_csv(pd.concat(out), folder / "historical-predictions.csv")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=RESULTS)
    historical(parser.parse_args().out)
