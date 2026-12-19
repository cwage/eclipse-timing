"""How do the same separation fits behave on Gaia spectra at lower resolution?"""

import argparse
from dataclasses import replace
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.ndimage import gaussian_filter1d

from .core import RESULTS, C, write_csv
from .hi_kovalev import locked as saved
from .hi_rave import read
from .hi_rave_plan import TIC, config
from .hi_rave_velocity import VEL, cases, columns
from .hi_slow_dates import fit_gain
from .profile_timing import locked
from .spectra import WAVE, Spectra

REGIONS = ("ca1", "ca2", "ca3", "metals")


def transfer(sp, d, offset, resolution=7500.0):
    vx = C * np.log(WAVE * 10)
    width = C / np.sqrt(8 * np.log(2)) * np.sqrt(resolution ** (-2) - 11500.0 ** (-2))
    sigma = width / np.median(np.diff(vx))
    if sigma < 0.4:
        raise ValueError("Use coarser resolution")
    # Retain only samples with a complete Gaussian kernel on every date.
    ok = (np.isfinite(sp.flux) & np.isfinite(sp.noise) & (sp.noise > 0)).all(axis=0)
    coverage = gaussian_filter1d(ok.astype(float), sigma, mode="constant")
    pos = d.x + offset
    keep = np.interp(pos, vx, coverage, left=0, right=0) > 1 - 1e-11
    if keep.sum() <= d.q.shape[1] + 6:
        raise ValueError("Incomplete common region")
    q = np.linalg.qr(d.q[keep])[0]
    part = replace(d, wave=d.wave[keep], flux=d.flux[keep], error=d.error[keep], q=q)
    smooth = gaussian_filter1d(np.nan_to_num(sp.flux, nan=1.0), sigma, axis=1)
    flux = np.stack([np.interp(pos[keep], vx, x) for x in smooth])
    return part, flux


def grid(d, p, offset):
    u = VEL - offset
    xx = columns(d, p, 0, u)
    zz = columns(d, p, 1, u)
    aa = (xx * xx).sum(axis=1)[:, None]
    bb = (zz * zz).sum(axis=1)[None]
    ab = xx @ zz.T
    f = p.scale[0]
    norm = f * f * aa + (1 - f) ** 2 * bb + 2 * f * (1.0 - f) * ab

    def measure(y):
        ya = (xx @ y)[:, None]
        yb = (zz @ y)[None]
        fixed = np.maximum(f * ya + (1.0 - f) * yb, 0.0) ** 2 / norm
        free = fit_gain(aa, ab, bb, ya, yb) + np.maximum(ya, 0.0) ** 2 / aa
        return np.stack([fixed, free])

    return measure


def evaluate(scores, gap, real):
    diff = VEL[:, None] - VEL[None, :]
    allowed = abs(diff) <= 135
    follow = np.sign(gap) * diff > 0
    for mode, z in zip(["fixed", "free"], scores, strict=True):
        all_best = np.where(allowed, z, -np.inf)
        with_sign = np.where(follow, all_best, -np.inf)
        i, j = np.unravel_index(np.argmax(all_best), z.shape)
        a, b = np.unravel_index(np.argmax(with_sign), z.shape)
        expected = z[diff == round(gap)].max()
        yield dict(
            mix=mode,
            v1=VEL[i],
            v2=VEL[j],
            best=diff[i, j],
            difference=diff[i, j] - gap,
            oriented=diff[a, b],
            oriented_miss=diff[a, b] - gap,
            gain=all_best[i, j],
            at_expected=expected,
            loss=all_best[i, j] - expected,
            other_side=not follow[i, j],
            real=real,
        )


def run(out):
    sp = Spectra.load(TIC)
    _, times, offset = config()
    predicted_gap = saved().query("section=='calcium' and model=='outer' and omitted==-1").gap.item()
    _, all_dates = locked(RESULTS)
    v = all_dates[all_dates.tic.eq(TIC) & all_dates["mask"].eq("all") & all_dates.model.eq("outer")]
    if not np.array_equal(v.transit_id.astype(int), sp.transit):
        raise ValueError("Gaia observation ordering")
    base = v.held1.to_numpy() - v.held2.to_numpy()
    ref = v.velocity1.to_numpy() - v.velocity2.to_numpy()
    adapted = [transfer(sp, read(region), offset) for region in REGIONS]
    print("Common samples", [len(d.y) for d, _ in adapted])
    rows = []
    for template, p, _ in cases():
        actual = [grid(d, p, offset) for d, _ in adapted]
        point = replace(p, shift=np.zeros((2, 1)))
        predicted = [grid(d, point, offset) for d, _ in adapted]
        for i in range(-1, len(sp.t)):
            if i < 0:
                matrices = [f(d.y) for f, (d, _) in zip(actual, adapted, strict=True)]
                gap = predicted_gap
                meta = dict(transit_id="RAVE", btjd=times[50], predicted=gap, all_dates=gap)
            else:
                matrices = [
                    f(d.project(1.0 - flux[i])) for f, (d, flux) in zip(predicted, adapted, strict=True)
                ]
                gap = base[i]
                meta = dict(transit_id=sp.transit[i], btjd=sp.t[i], predicted=gap, all_dates=ref[i])
            for section, scores in [
                ("triplet", sum(matrices[:3])),
                ("metals", matrices[-1]),
                ("optical", sum(matrices)),
            ]:
                for row in evaluate(scores, gap, i < 0):
                    rows.append(dict(**meta, section=section, template=template, **row))
        print(template, flush=True)
    q = pd.DataFrame(rows)
    close = q[(q.predicted > 55) & q.section.eq("optical") & q.mix.eq("fixed")]
    print(
        close[["template", "btjd", "predicted", "best", "oriented", "loss"]]
        .round(2)
        .to_string(index=False)
    )
    write_csv(q, out / "hi-rave-control.csv")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out", type=Path, default=RESULTS)
    run(p.parse_args().out)
