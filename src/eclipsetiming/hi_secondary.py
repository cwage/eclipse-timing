"""Half-cycle check for the weak secondary eclipse, with the primary removed per visit."""

import argparse
from pathlib import Path

import numpy as np
import pandas as pd

from .core import RESULTS, table, write_csv
from .hi_clock import SCIENCE, STEP, dip
from .hi_compare import DRAWS, groups
from .hi_first import series

# Avoid testing the very phase removed below.
PHASES = STEP[(STEP >= 0.1) & (STEP <= 0.9)]
INDEX = int(np.nonzero(PHASES == 0.5)[0].item())


def profile(c):
    ph = c.phases["wide"]
    primary = c.residual(dip(ph, c.o) / c.sigma)
    y = c.clean
    z = c.residual(dip(ph[:, None] - PHASES, c.o) / c.sigma[:, None])
    z -= primary[:, None] * ((primary @ z) / (primary @ primary))
    return np.stack([y @ z, np.sum(z * z, axis=0)])


def statistics(a, b):
    if np.min(b) <= 0:
        raise ValueError("Unusable comparison")
    return a / np.sqrt(b)


def check(profiles, seed, draws=DRAWS):
    n = len(profiles)
    a, b = profiles.sum(axis=0)
    z = statistics(a, b)
    omit = profiles.sum(axis=0)[:, INDEX] - profiles[:, :, INDEX]
    omitted = 100 * omit[:, 0] / omit[:, 1]
    rng = np.random.default_rng(seed)
    az = np.zeros(draws)
    bz = np.zeros(draws)
    for num, den in profiles:
        idx = rng.integers(len(PHASES), size=draws)
        az += num[idx]
        bz += den[idx]
    random = statistics(az, bz)
    exceed = sum(random >= z[INDEX])
    return dict(
        visits=n,
        depth_pct=100 * a[INDEX] / b[INDEX],
        err_pct=100 / np.sqrt(b[INDEX]),
        z=z[INDEX],
        positive=sum(profiles[:, 0, INDEX] > 0),
        min_omit=omitted.min(),
        max_omit=omitted.max(),
        draws=draws,
        exceed=exceed,
        p=(exceed + 1) / (draws + 1),
        rank=1 + sum(z > z[INDEX]),
        peak_phase=PHASES[z.argmax()],
        peak=z.max(),
        scatter=random.std(),
    )


def run(out):
    coverage = table("hi-coverage", RESULTS)
    coverage = coverage[(coverage.measured > 0) & (coverage.aperture > 0)]
    details = []
    stats = []
    for star in (SCIENCE, 3, 9):
        for method in ("flux", "aperture"):
            profiles = {}
            for visit in coverage.visit:
                c = series(visit, star, method)
                p = profile(c)
                profiles[visit] = p
                a, b = p[:, INDEX]
                details.append(
                    dict(
                        visit=visit,
                        method=method,
                        star=star,
                        frames=len(c.data),
                        depth_pct=100 * a / b,
                        err_pct=100 / np.sqrt(b),
                        num=a,
                        den=b,
                    )
                )
            for j, (name, g) in enumerate(groups(coverage)):
                if len(g) < 2:
                    continue
                stat = check(np.stack([profiles[v] for v in g.visit]), 142078 + j)
                stats.append(dict(sample=name, method=method, star=star, **stat))
    frame = pd.DataFrame(stats)
    print(
        frame[
            (frame["sample"] == "validation")
            | ((frame.star == SCIENCE) & (frame["sample"].isin(["later", "all"])))
        ]
        .round(4)
        .to_string(index=False)
    )
    write_csv(pd.DataFrame(details), out / "hi-secondary-visits.csv")
    write_csv(frame, out / "hi-secondary.csv")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out", type=Path, default=RESULTS)
    run(p.parse_args().out)
