"""Compare line models using Gaia alone and using the clip's fixed eclipse times."""

import argparse
from dataclasses import replace
from pathlib import Path

import numpy as np
import pandas as pd

from .comparison_profiles import inputs
from .core import BJD0, DAY, RESULTS, write_csv
from .gaia_profiles import evaluate_series
from .line_templates import BORDERS, MODES, fit, predict
from .original import HOURS, TIC, fold
from .original_checks import catalog


def fix(d, delay=0.0):
    # Positive recession, with the more strongly eclipsed star approaching after eclipse.
    return replace(d.sample, u=-np.sin(2 * np.pi * fold(BJD0 + d.t - delay * d.delay / DAY) / HOURS))


def select(sample, index, train):
    if index == -1:
        return sample
    weight = sample.weight.copy()
    if train:
        weight[index] = 0
    else:
        weight[np.arange(len(weight)) != index] = 0
    return replace(sample, weight=weight)


def boundary(kind, p):
    return any(
        min(abs(lo - v), abs(hi - v)) < 0.001
        for (lo, hi), v in zip([BORDERS[k] for k in MODES[kind]], p, strict=True)
    )


def checks(d):
    rows = []
    visits: list[dict] = []
    for delay in [0.0, 1.0, -1.0]:
        sample = fix(d, delay)
        for model in ["one", "static", "binary", "outer"]:
            for hide in [-1, 0, 1, 2] if delay == 0 else [-1]:
                # Exclude an entire line when estimating velocities. For that comparison,
                # fit depths for the excluded line on training dates only, then score
                # just the excluded line on the unseen dates.
                total = []
                for group in [-1, *np.unique(d.group)]:
                    keep = d.group != group
                    train = sample.subset(keep)
                    p, coeff = fit(select(train, hide, True), model, 0.0)
                    if hide >= 0:
                        from .line_templates import paths, projected

                        coeff = projected(train, paths(train, model), p, 1.0)[2]
                    row = dict(
                        delay=delay,
                        model=model,
                        omit_line=hide,
                        block=group,
                        boundary=boundary(model, p),
                        **dict(zip(MODES[model], p, strict=True)),
                    )
                    rows.append(row)
                    if group == -1:
                        continue
                    test = select(sample.subset(~keep), hide, False)
                    _, loss = predict(test, model, p, coeff)
                    total.extend(loss)
                    visits.extend(
                        dict(
                            delay=delay,
                            model=model,
                            omit_line=hide,
                            block=group,
                            transit_id=tid,
                            loss=error,
                        )
                        for tid, error in zip(d.ids[~keep], loss, strict=True)
                    )
                print(delay, model, hide, round(sum(total), 4), flush=True)
    return pd.DataFrame(rows), pd.DataFrame(visits)


def run(out):
    d = inputs(TIC, catalog())
    r, v = evaluate_series(TIC, d, False)
    write_csv(pd.DataFrame(r), out / "original-profiles.csv")
    write_csv(pd.DataFrame(v), out / "original-profile-visits.csv")
    params, loss = checks(d)
    write_csv(params, out / "original-fixed.csv")
    write_csv(loss, out / "original-fixed-visits.csv")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out", type=Path, default=RESULTS)
    run(p.parse_args().out)
