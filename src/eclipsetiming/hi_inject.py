"""Trace synthetic missing light through the three adjacent stellar positions."""

import argparse
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.special import ndtr

from .core import DERIVED, RESULTS, targets, write_csv
from .hi_batch import windows
from .hi_clock import SCIENCE, TIC, dip, prepare
from .hi_first import load
from .hi_patches import STARS, Patches, U, V, detector, sky_patches
from .hi_phot import extract, grid, med, response, train

INJECT = np.array([0.035, 0.020, 0.020])
LOCATIONS = np.array([0.25, 0.66, 0.84])
SOURCES = STARS[:3]
SKY_TEST = ("A08", "A16", "A26", "B08")


def gaussian(z, s):
    return ndtr((z + 0.5) / s) - ndtr((z - 0.5) / s)


def halo(u, v):
    # The broad component is intentionally larger than the measured sharp core.
    return 0.90 * gaussian(u, 0.53) * gaussian(v, 0.45) + 0.10 * gaussian(u, 1.5) * gaussian(v, 1.5)


def signals(p, phot):
    o = targets().loc[TIC]
    q = (p.index.btjd.to_numpy() - o.epoch_btjd) / o.inner_days
    amplitudes = np.array([med(phot.flux[phot.star == star]) for star in SOURCES])
    if not np.isfinite(amplitudes).all() or np.any(amplitudes <= 0):
        raise ValueError("Missing stellar flux")
    factor = dip(q[:, None] - LOCATIONS, o) * INJECT
    return factor * amplitudes


def perturb(p, power, mode, full=False):
    x, y, correction = grid(p)
    model = train(p, x, y) if mode == "empirical" else None
    centres = np.rint(np.nan_to_num(p.xy)).astype(int)
    if full:
        image, origin, xy, good = detector(p.index)
        if not np.allclose(xy, p.xy, equal_nan=True, atol=1.0e-8, rtol=0):
            raise ValueError("Changed registration")
        image = image.astype(float)
        yy, xx = np.indices(image.shape[1:])
    else:
        # Offset in detector pixels from the centre of each 9 × 9 stored patch.
        image = p.data.astype(float)
        xx, yy = U, V
    for j in range(3):
        use = np.flatnonzero((power[:, j] > 1e-6) & np.isfinite(p.xy[:, j, 0]))
        if not len(use):
            continue
        loc = p.xy[use, j] + correction[use]
        if full:
            delta = loc - origin[use]
            dx, dy = (delta[:, k, None, None] for k in range(2))
            position = p.xy[use, j, 0]
            amp = power[use, j, None, None]
        else:
            delta = loc[:, None, :] - centres[use]
            dx, dy = (delta[:, :, k, None, None].reshape(-1, 1, 1) for k in range(2))
            position = np.repeat(p.xy[use, j, 0], len(STARS))
            amp = power[use, j, None, None, None]
        u, v = xx - dx, yy - dy
        shape = halo(u, v) if mode == "halo" else response(u, v, position, model)
        image[use] -= amp * shape.reshape(image[use].shape)
    if full:
        return Patches(
            p.index, p.xy, *sky_patches(image, origin, centres, good, p.index.btjd.to_numpy())
        )
    return Patches(p.index, p.xy, image, p.sky, p.support)


def recover(c, y=None):
    mat = dip(c.phases["reference"][:, None] - LOCATIONS, c.o)
    x = c.residual(mat / c.sigma[:, None])
    obs = c.clean if y is None else c.residual(y / c.sigma)
    b, _, rank, _ = np.linalg.lstsq(x, obs, rcond=None)
    if rank != len(LOCATIONS):
        raise ValueError("Inadequate phase coverage for injection")
    return b


def check(name, mode, full=False):
    p = Patches.load("hi-" + name, DERIVED)
    real = load(name)
    injected = perturb(p, signals(p, real), mode, full)
    synthetic = extract(injected)
    out = []
    for star in SOURCES:
        original = real[real.star == star].set_index("file", drop=False)
        change = synthetic[synthetic.star == star].set_index("file").loc[original.index]
        for key in ["flux", "aperture"]:
            baseline = prepare(original, key)
            new = original.copy()
            new[key] = change[key]
            rerun = prepare(new, key)
            before = baseline.data[key].to_numpy()
            after = change.loc[baseline.data.index, key].to_numpy()
            if not np.isfinite(after).all():
                raise ValueError("Missing an injected measurement")
            fixed = recover(baseline, (before - after) / med(original[key]))
            refit = recover(rerun) - recover(baseline)
            for i, source in enumerate(SOURCES):
                out.append(
                    dict(
                        visit=name,
                        shape=mode,
                        recompute_sky=full,
                        method=key,
                        inject_star=source,
                        measure_star=star,
                        phase=LOCATIONS[i],
                        input_pct=100 * INJECT[i],
                        before=len(before),
                        after=len(rerun.data),
                        changed=len(set(baseline.data.index) ^ set(rerun.data.index)),
                        added_pct=100 * fixed[i],
                        refit_pct=100 * refit[i],
                        transfer=fixed[i] / INJECT[i],
                        transfer_refit=refit[i] / INJECT[i],
                    )
                )
    return pd.DataFrame(out)


def run(folder, subset, full):
    observed = []
    for r in windows(subset):
        if full and r.visit not in SKY_TEST:
            continue
        data = load(r.visit)
        available = data[(data.star == SCIENCE) & ~data.listed].flux.count()
        if available < 100:
            print("Insufficient usable measurements", r.visit, available, flush=True)
            continue
        for mode in ["halo"] if full else ["empirical", "halo"]:
            z = check(r.visit, mode, full)
            observed.append(z)
            sample = z[(z.measure_star == SCIENCE) & (z.method == "flux")]
            print(
                r.visit,
                mode,
                "full" if full else "patch",
                sample.added_pct.round(4).tolist(),
                sample.refit_pct.round(4).tolist(),
                flush=True,
            )
    if not observed:
        raise ValueError("No usable visits selected")
    frame = pd.concat(observed, ignore_index=True)
    write_csv(frame, folder / ("hi-sky-injection.csv" if full else "hi-injection.csv"))


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--raw", action="store_true")
    p.add_argument("--out", type=Path)
    p.add_argument("visits", nargs="*")
    args = p.parse_args()
    dest = args.out or (DERIVED if args.raw else RESULTS)
    if args.visits and dest.resolve() in (DERIVED, RESULTS):
        p.error("Choose a separate directory for a subset")
    run(dest, args.visits, args.raw)
