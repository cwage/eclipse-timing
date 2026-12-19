"""Conditional recovery of competing spectral separations in a RAVE-like exposure."""

import argparse
from pathlib import Path

import numpy as np
import pandas as pd

from .core import DERIVED, RESULTS, table, write_csv
from .hi_rave import read
from .hi_rave_plan import TIC, config
from .hi_rave_velocity import VEL, cases, columns
from .orbit import covariance, elements, gaia_days, orbit_table, projected

DRAWS = 10000


def bank(d, p, offset):
    u = VEL - offset
    a = columns(d, p, 0, u)
    b = columns(d, p, 1, u)
    pairs = []
    for gap in [52, 63]:
        f = p.scale[0]
        x = (f * a[gap:] + (1 - f) * b[:-gap]).reshape(-1, len(d.wave))
        pairs.append(x / np.linalg.norm(x, axis=1)[:, None])
    return pairs


def blocks_of_flux(wave, residual, matrix, chunk):
    _, g = np.unique(np.floor(wave / chunk), return_inverse=True)
    part = np.zeros((g.max() + 1, len(matrix)))
    np.add.at(part, g, residual[:, None] * matrix.T)
    return part


def evaluate(regions, chunk, truth, rng, draws=DRAWS):
    base = [sum(np.maximum(m[k] @ d.y, 0.0) ** 2 for d, m in regions) for k in [0, 1]]
    j = base[truth].argmax()
    actual = base[0].max() - base[1].max()
    recover = [np.zeros((draws, len(b))) for b in base]
    for d, m in regions:
        v = m[truth][j]
        model = v * max(0.0, v @ d.y)
        residual = d.y - model
        if chunk:
            blocks = [blocks_of_flux(d.wave, residual, x, chunk) for x in m]
            random = 2.0 * rng.integers(0, 2, size=(draws, len(blocks[0]))) - 1
        else:
            blocks = [x.T for x in m]
            random = rng.standard_normal((draws, len(d.y)))
        for k, x in enumerate(m):
            recover[k] += np.maximum(random @ blocks[k] + x @ model, 0.0) ** 2
    delta = recover[0].max(axis=1) - recover[1].max(axis=1)
    return dict(
        actual=actual,
        injected=(52, 63)[truth],
        draws=len(delta),
        accuracy=np.mean(delta * (1 - 2 * truth) > 0),
        at_least=np.mean(delta >= actual),
        low=np.percentile(delta, 2.5),
        median=np.median(delta),
        high=np.percentile(delta, 97.5),
    )


def celestial():
    o, t, _ = config()
    d = orbit_table(DERIVED).loc[o.source_id]
    par = np.random.default_rng(481).multivariate_normal(
        elements(o), covariance(d), size=20000, method="cholesky"
    )
    _, speed = projected(gaia_days(t[50]), par)
    _, ref = projected(gaia_days(t[50]), elements(o))
    calc = table("hi-rave-forecast", RESULTS)
    fit = calc.query("omitted==-1 and model=='outer' and section=='calcium'").iloc[0]
    q = table("gaia-profiles", RESULTS)
    r = q[(q.tic == TIC) & q["mask"].eq("all") & q.model.eq("outer") & (q.excluded == -1)].iloc[0]
    for key, k, x in [("slow", r.B, fit.slow), ("fast", r.A, fit.fast), ("gap", r.A - r.B, fit.gap)]:
        values = x + k * (speed - ref)
        yield dict(
            quantity=key,
            nominal=x,
            draws=len(values),
            low=np.percentile(values, 2.5),
            median=np.median(values),
            high=np.percentile(values, 97.5),
        )


def run(out):
    rng = np.random.default_rng(9328)
    offset = config()[2]
    results = []
    for name, p, _ in cases():
        data = []
        for label in ["ca1", "ca2", "ca3", "metals"]:
            d = read(label)
            data.append((d, bank(d, p, offset)))
        for section, regions in [("metals", data[-1:]), ("triplet", data[:-1]), ("optical", data)]:
            for chunk in [0, 2, 5, 10]:
                for k in range(2):
                    r = evaluate(regions, chunk, k, rng)
                    results.append(dict(template=name, section=section, chunk=chunk, **r))
        print(name, flush=True)
    q = pd.DataFrame(results)
    print(q.query("chunk==5 and template in ('calcium','published')").round(3).to_string(index=False))
    write_csv(q, out / "hi-rave-noise.csv")
    write_csv(pd.DataFrame(celestial()), out / "hi-rave-astrometry.csv")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out", type=Path, default=RESULTS)
    run(p.parse_args().out)
