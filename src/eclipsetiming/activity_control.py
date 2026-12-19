"""Check for false loss of coherence using the real HD 268852 observing times."""

import argparse
from dataclasses import replace
from pathlib import Path

import numpy as np
import pandas as pd

from .activity import TIC
from .activity_transfer import best, evaluate, model, visits
from .core import DERIVED, RESULTS, table, write_csv


def run(folder):
    samples = visits(4)
    ids = table("cohort-crosswalk", DERIVED)
    period = ids[(ids.TICID == TIC) & (ids.release == 18342591)].iloc[0].adopted_period
    fits = table("activity-periods", RESULTS)
    freq = fits[fits.mask_sigma == 4].set_index("sector").peak_day
    rows = []
    for phase, signal in [(0.0, [2.0, 0.0]), (0.25, [0.0, 2.0])]:
        testdata = []
        for s in samples:
            f = freq[s.sector]
            noise = s.flux - s.wave(f) @ model([s], f)[0]
            testdata.append(replace(s, flux=noise + s.wave(1 / period) @ signal))
        for omit in range(4):
            train = [s for s in testdata if s.season != omit]
            test = [s for s in testdata if s.season == omit]
            f, b = best(train)
            r = evaluate(test, f, b)
            rows.append(
                dict(
                    injected_period=period,
                    injected_phase=phase,
                    omitted_season=omit,
                    period_day=1 / f,
                    amplitude_pct=np.linalg.norm(b),
                    **r,
                )
            )
    output = pd.DataFrame(rows)
    print(
        output[["omitted_season", "period_day", "amplitude_pct", "n_sectors", "n_improved", "gain_pct"]]
    )
    write_csv(output, folder / "activity-control.csv")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out", type=Path, default=RESULTS)
    run(p.parse_args().out)
