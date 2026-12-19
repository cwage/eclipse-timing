"""Profile the velocity separation in RAVE at several assumptions about the stars."""

import argparse
from dataclasses import replace
from pathlib import Path

import numpy as np
import pandas as pd

from .core import RESULTS, write_csv
from .hi_photosphere import broaden, key, templates
from .hi_rave import predicted, read, trials
from .hi_rave_plan import config
from .hi_slow_dates import fit_gain

VEL = np.arange(-80.0, 161.0)
REGIONS = [
    "metals",
    "no_iron",
    "iron",
    "ca1",
    "ca2",
    "ca3",
    "extra",
    "extra_weak",
    "extra_blue",
    "extra_red",
    "paschen",
    "oxygen",
    "full",
    "extended",
]


def columns(d, p, i, v):
    """Preintegrate the small exposure drift by 21-point trapezoidal quadrature."""
    x, z = templates("G", p.stars[i], p.resolution)
    h = broaden(z, p.width[i])
    speed = p.shift[i]
    drift = speed[::5] - np.trapezoid(speed) / (len(speed) - 1) if len(speed) > 1 else np.zeros(1)
    positions = d.x[None] - v[:, None]
    if positions.min() - max(drift) < x[0] or positions.max() - min(drift) > x[-1]:
        raise ValueError("Truncated trial spectrum")
    depth = np.zeros_like(positions)
    for j, w in enumerate(drift):
        depth += np.interp(positions - w, x, h) * (
            0.5 if len(drift) > 1 and (j == 0 or j == len(drift) - 1) else 1.0
        )
    return d.project(depth / max(1, len(drift) - 1))


def pair_scores(y, x, z, f):
    aa = (x * x).sum(axis=1)[:, None]
    bb = (z * z).sum(axis=1)[None]
    ab = x @ z.T
    ya = (x @ y)[:, None]
    yb = (z @ y)[None]
    flex = fit_gain(aa, ab, bb, ya, yb) + np.maximum(ya, 0.0) ** 2 / aa
    num = f * ya + (1 - f) * yb
    den = f**2 * aa + (1.0 - f) ** 2 * bb + 2 * f * (1.0 - f) * ab
    return np.maximum(num, 0.0) ** 2 / den, flex


def measure(d, p, one, v):
    y = d.y
    a = columns(d, p, 0, v)
    b = columns(d, p, 1, v)
    fixed, flex = pair_scores(y, a, b, p.scale[0])
    h = columns(d, one, 0, v)
    score = np.maximum(h @ y, 0.0) ** 2 / (h * h).sum(axis=1)
    return score, fixed, flex


def cases():
    models = {q.label: q for q in predicted()}
    more = {q.label: q for q in trials(models)}
    yield "calcium", models["outer"], models["one"]
    yield "weak", models["outer_metals"], models["one_metals"]
    yield (
        "hot",
        replace(models["outer"], stars=(key(7000), key(6400))),
        replace(models["one"], stars=(key(6600),)),
    )
    yield "published", more["pub_atmospheres"], more["pub_one"]


def curve(score, fixed, flex, offset):
    for gap in range(-135, 136):
        j = VEL - gap
        good = (j >= VEL.min()) & (j <= VEL.max())
        lags = (j[good] - VEL.min()).astype(int)
        h = np.flatnonzero(good)
        value = fixed[h, lags]
        alt = flex[h, lags]
        i = value.argmax()
        m = alt.argmax()
        yield dict(
            gap=gap,
            gain=value[i],
            v1=VEL[h[i]],
            v2=j[h[i]],
            free_gain=alt[m],
            free_v1=VEL[h[m]],
            free_v2=j[h[m]],
            single=score.max(),
            single_velocity=VEL[score.argmax()],
            offset=offset,
        )


def summary(table):
    best = table.loc[table.gain.idxmax()]
    best_free = table.loc[table.free_gain.idxmax()]
    at = table.set_index("gap")
    return dict(
        single=best.single,
        single_velocity=best.single_velocity,
        v1=best.v1,
        v2=best.v2,
        gap=best.gap,
        gain=best.gain,
        zero=at.loc[0, "gain"],
        gap52=at.loc[52, "gain"],
        gap63=at.loc[63, "gain"],
        gap60=at.loc[60, "gain"],
        free_gap=best_free.gap,
        free_v1=best_free.free_v1,
        free_v2=best_free.free_v2,
        free_gain=best_free.free_gain,
        free52=at.loc[52, "free_gain"],
        free63=at.loc[63, "free_gain"],
    )


def run(out):
    offset = config()[2]
    spectra = []
    rows = []
    for label, p, one in cases():
        results = {}
        for region in REGIONS:
            d = read(region)
            results[region] = measure(d, p, one, VEL - offset)
        for combined, parts in [
            ("triplet", ["ca1", "ca2", "ca3"]),
            ("optical", ["ca1", "ca2", "ca3", "metals"]),
            ("outside", ["extra_blue", "extra_red"]),
        ]:
            # Separate continuum and amplitude in each region. Common velocities.
            results[combined] = tuple(sum(b[k] for b in [results[v] for v in parts]) for k in range(3))
        for region, trio in results.items():
            d = pd.DataFrame(curve(trio[0], trio[1], trio[2], offset))
            spectra.append(d.assign(template=label, region=region))
            rows.append(dict(template=label, region=region, **summary(d)))
        print(label, flush=True)
    r = pd.DataFrame(rows)
    print(r.query("region in ('metals','triplet','optical')").round(1).to_string(index=False))
    write_csv(r, out / "hi-rave-velocity.csv")
    write_csv(pd.concat(spectra, ignore_index=True), out / "hi-rave-separation.csv")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out", type=Path, default=RESULTS)
    run(p.parse_args().out)
