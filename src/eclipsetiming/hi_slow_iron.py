"""Show the changing native samples at a deep blend near Fe I, separate from calcium."""

import argparse
from pathlib import Path

import numpy as np
import pandas as pd

from .core import PRIMARY, RESULTS, C, write_csv
from .hi_slow import positive, setup
from .hi_slow_dates import clusters

REST = 869.1034343460435  # nm, deepest sample in the PHOENIX 6000 K convolved line
CENTRES = np.arange(-35, 85.01, 0.5)


def bins(s):
    v = s.B * s.slow
    # Eight transits at each extreme. Keep the intermediate light too.
    rank = v.argsort().argsort()
    return np.select([rank < 8, rank >= len(s.t) - 8], [-1, 1], default=0)


def model(s):
    y = s.data.project(s.data.depth)
    x = s.mapped(0, s.fast)
    z = s.mapped(1, s.slow * s.B)
    f, w, _ = positive(y, x, z)
    return f * s.sampled(0, s.fast), w * s.sampled(1, s.slow * s.B)


def mean(s, a, rows, weighted=True):
    scale = s.data.scale[rows] if weighted else np.ones(sum(rows))
    return np.average(a[rows], axis=0, weights=scale**2)


def stack(s):
    order = bins(s)
    a, b = model(s)
    for group in [-1, 0, 1]:
        use = order == group
        measured = mean(s, 1 - s.data.depth, use)
        broad = mean(s, a, use)
        narrow = mean(s, b, use)
        w = mean(s, s.B * s.slow, use) + s.gamma
        stdev = 1 / np.linalg.norm(s.data.scale[use])
        for j in np.flatnonzero(abs(s.wave - 869.175) < 0.31):
            yield dict(
                group=group,
                n=use.sum(),
                speed=w,
                expected_nm=REST * np.exp(w / C),
                wave=s.wave[j],
                observed=measured[j],
                nominal_error=stdev,
                model_fast=broad[j],
                model_slow=narrow[j],
            )


def probe(wave, centres, sigma=14.0, extent=85.0, order=1):
    v = C * np.log(wave / REST)
    use = abs(v - 25) < extent
    x = v[use]
    q = np.linalg.qr(np.polynomial.legendre.legvander((x - 25) / extent, order))[0]
    lines = np.exp(-0.5 * ((x[None] - centres[:, None]) / sigma) ** 2)
    lines -= (lines @ q) @ q.T
    norm = np.linalg.norm(lines, axis=1)
    if norm.min() < 0.1:
        raise ValueError("Insufficient line coverage")
    return use, lines / norm[:, None], norm


def check(s):
    rank = bins(s)
    nights = clusters(s.t)
    broad, _ = model(s)
    # Keep the uncorrected and corrected cases side by side.
    choices = [
        ("raw", 14.0, 85.0, 1),
        ("fast_removed", 14.0, 85.0, 1),
        ("narrow", 11.0, 85.0, 1),
        ("wide", 21.0, 85.0, 1),
        ("short", 14.0, 70.0, 1),
        ("long", 14.0, 99.0, 1),
        ("flat", 14.0, 85.0, 0),
        ("quadratic", 14.0, 85.0, 2),
        ("equal", 14.0, 85.0, 1),
    ]
    for name, sigma, extent, order in choices:
        use, bank, norm = probe(s.wave, CENTRES, sigma, extent, order)
        flux = s.data.depth - broad if name == "fast_removed" else s.data.depth
        for group in [-1, 0, 1]:
            all_rows = rank == group
            for omit in np.r_[-1, np.unique(nights[all_rows])]:
                sel = all_rows & (nights != omit)
                y = mean(s, flux, sel, name != "equal")[use]
                score = bank @ y
                i = score.argmax()
                pred = mean(s, s.B * s.slow, sel, name != "equal") + s.gamma
                best = CENTRES[i]
                yield dict(
                    variant=name,
                    group=group,
                    omit=omit,
                    n=sel.sum(),
                    centre_kms=best,
                    centre_nm=REST * np.exp(best / C),
                    predicted=pred,
                    difference=best - pred,
                    depth=score[i] / norm[i],
                    edge=(i == 0 or i == len(CENTRES) - 1 or score[i] <= 0),
                )


def run(out):
    s = setup(PRIMARY[0], source="calcium")
    a = pd.DataFrame(stack(s))
    b = pd.DataFrame(check(s))
    d = pd.DataFrame(
        dict(
            transit_id=s.transit,
            btjd=s.t,
            night=clusters(s.t),
            group=bins(s),
            scale=s.data.scale,
            fast=s.fast + s.gamma,
            slow=s.slow * s.B + s.gamma,
        )
    )
    print(b[b.omit.eq(-1)].pivot(index="variant", columns="group", values="centre_kms").to_string())
    write_csv(a, out / "hi-iron-flux.csv")
    write_csv(b, out / "hi-iron-centres.csv")
    write_csv(d, out / "hi-iron-visits.csv")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out", type=Path, default=RESULTS)
    run(p.parse_args().out)
