"""Score eclipse schedules on older survey light, without moving any eclipse."""

import argparse
from pathlib import Path

import numpy as np
import pandas as pd

from .core import DAY, DERIVED, PRIMARY, RESULTS, table, targets, write_csv
from .free_compare import candidates, components
from .free_period import PIVOT
from .ground import regressors
from .hi_wise_test import sample as wise_visits


def brightness(tic):
    archive = table("archive-photometry", DERIVED)
    ground = archive[(archive.tic == tic) & (archive.source == "ASAS3")]
    if len(ground):
        yield "ASAS-3", ground.btjd.to_numpy(), ground.dmag.to_numpy(), None
    for band, group in table(f"asassn-{tic}").groupby("band"):
        yield "ASAS-SN_" + band, group.btjd.to_numpy(), group.dmag.to_numpy(), None
    wise = table("hi-wise", DERIVED)
    for band, group in wise_visits(wise[wise.tic == tic], "standard").groupby("band"):
        yield "WISE_" + band, group.btjd.to_numpy(), group.magnitude.to_numpy(), group.visit.to_numpy()


def loss(x, y, group, multiplicity, center):
    # Block cross-products let each resample refit every brightness coefficient.
    a = np.column_stack((x, y))
    if center:
        a = a[:, 1:]
        a = a - pd.DataFrame(a).groupby(group).transform("mean").to_numpy()
    stats = np.zeros((multiplicity.shape[1], a.shape[1], a.shape[1]))
    np.add.at(stats, group, a[:, :, None] * a[:, None, :])
    cross = (multiplicity @ stats.reshape(len(stats), -1)).reshape(-1, a.shape[1], a.shape[1])
    xx, xy = cross[:, :-1, :-1], cross[:, :-1, -1]
    good = np.linalg.cond(xx) < 1e9
    if not good[0]:
        raise ValueError("Insufficient phase coverage")
    beta = np.full_like(xy, np.nan)
    beta[good] = np.linalg.solve(xx[good], xy[good, :, None])[:, :, 0]
    return cross[:, -1, -1] - np.sum(xy * beta, axis=1), beta[0, -2]


def run(out):
    rows = []
    for tic in PRIMARY:
        o = targets().loc[tic]
        models = dict(candidates(out, tic))
        for label, t, y, visit in brightness(tic):
            block = np.floor(t / 14) if visit is None else visit
            keys, g = np.unique(block, return_inverse=True)
            n = len(keys)
            rng = np.random.default_rng(74716 + tic)
            counts = np.vstack((np.ones(n), rng.multinomial(n, np.full(n, 1 / n), size=4096)))
            scores = {}
            for name, model in models.items():
                shift = sum(components(model, t - PIVOT))
                q = (t - o.epoch_btjd - shift / DAY) / o.inner_days
                scores[name] = loss(regressors(q, o.sigma_phase), y, g, counts, visit is not None)
            for kind in ("sine", "ellipse"):
                best, depth = scores[kind]
                alt, depth_alt = scores[kind + "-other"]
                delta = 100 * (1 - best / alt)
                low, high = np.nanquantile(delta[1:], [0.025, 0.975])
                rows.append(
                    dict(
                        tic=tic,
                        series=label,
                        model=kind,
                        n=len(t),
                        blocks=n,
                        min_btjd=t.min(),
                        max_btjd=t.max(),
                        depth_mag=depth,
                        alt_depth_mag=depth_alt,
                        improvement_pct=delta[0],
                        lo_pct=low,
                        hi_pct=high,
                        valid=np.isfinite(delta[1:]).sum(),
                    )
                )
    scores = pd.DataFrame(rows)
    write_csv(scores, out / "free-period-archive.csv")
    print(
        scores[
            ["tic", "series", "model", "n", "depth_mag", "improvement_pct", "lo_pct", "hi_pct", "valid"]
        ]
        .round(4)
        .to_string(index=False)
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=RESULTS)
    run(parser.parse_args().out)
