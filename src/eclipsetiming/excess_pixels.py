"""Inspect the pixels around both signs of the strongest seven-exposure peaks per sector."""

import argparse
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.optimize import minimize_scalar

from .core import DAY, DERIVED, RESULTS, table, write_csv
from .excess import SAMPLE, TIC, model, other_cycles, reference, turns
from .orbit import solve
from .qlp import check_archive
from .tess import centroid, extract


def selected(folder=RESULTS):
    peaks = table("excess-peaks", folder)
    return peaks[(peaks.width == 7) & (peaks["rank"] == 1)]


def label(s, sign):
    return f"s{s}_{'bright' if sign > 0 else 'faint'}"


def prepare(folder):
    m = model()
    rows = {}
    for sec, peaks in selected().groupby("sector"):
        _, raw = extract(TIC, sec, m[0])
        if raw is None:
            raise ValueError("Stamp unavailable")
        good = raw.use[:, 0]
        t = raw.t[good]
        pixels = raw.pixels[good]
        q = turns(t, m)
        width = np.median(np.diff(q))
        for p in peaks.itertuples():
            name = label(sec, p.sign)
            ix = np.flatnonzero(abs(t - p.btjd) < 210.0 / 1440)
            plan = other_cycles(q, width, ix)
            ref = reference(pixels, plan)
            ref_flux = reference(raw.flux[good, 0], plan)
            if np.max(abs(t[ix] - p.btjd)) < 99 / 1440 or not np.min(abs(t - p.btjd)) * DAY < 0.01:
                raise ValueError("Peak cadence or required window unavailable")
            rows[name + "_stamp"] = pixels[ix]
            rows[name + "_model"] = ref.astype("float32")
            rows[name + "_light"] = np.column_stack(
                [t[ix], raw.flux[good, 0][ix], ref_flux, raw.sky[good][ix], plan[2].sum(axis=1), q[ix]]
            )
        rows[f"s{sec}_aperture"] = raw.aperture
        print(sec, len(t), flush=True)
    check_archive(folder / "excess-pixels.npz", rows)


def local(t, btjd):
    dist = abs(t - btjd) / SAMPLE
    center = dist < 3.5
    base = (dist > 12.5) & (dist < 30.5)
    return center, base


def contrast(t, y, btjd):
    center, base = local(t, btjd)
    if center.sum() < 4 or base.sum() < 12:
        return np.nan
    level = 0.5 * (np.median(y[base & (t < btjd)]) + np.median(y[base & (t > btjd)]))
    return np.median(y[center]) - level


def clock_fit(t, flux, ref, btjd):
    """Fit a brightness offset, slope, depth and a rigid phase shift to the short window."""
    center, base = local(t, btjd)
    t = (t - btjd) * DAY
    fit = abs(t) < 30.5 * 200
    if not np.all(np.diff(t[fit]) < 201.0):
        raise ValueError("Peak lacks contiguous support")
    use = fit & (t >= t.min() + 600) & (t <= t.max() - 600)

    def residual(dt):
        model = np.interp(t - dt, t, ref)
        x = np.column_stack([np.ones_like(t), t / 3600, model - np.median(model)])
        return flux - x @ solve(x[use], flux[use])

    def loss(dt):
        return np.mean(residual(dt)[use] ** 2)

    grid = np.linspace(-600, 600, 61)
    costs = np.array([loss(k) for k in grid])
    k = int(np.argmin(costs))
    fit_dt = minimize_scalar(loss, method="bounded", bounds=(grid[max(k - 1, 0)], grid[min(k + 1, 60)]))
    r = residual(fit_dt.x)
    return fit_dt.x, r


def archived(r, q, m):
    good = (q[:, 5] == 1) & np.isfinite(q[:, 6])
    t = q[good, 4]
    f = q[good, 6]
    qturn = turns(t, m)
    ii = np.flatnonzero(abs(t - r.btjd) < 0.15)
    plan = other_cycles(qturn, np.median(np.diff(qturn)), ii)
    ref = reference(f, plan)
    flux = 1.0e3 * (f[ii] - ref) / np.median(f)
    return int((abs(t - r.btjd) < 3.5 * SAMPLE).sum()), contrast(t[ii], flux, r.btjd), t[ii], flux


def analyze(folder):
    m = model(folder)
    summary = []
    curves = []
    images = {}
    with (
        np.load(DERIVED / "excess-pixels.npz", allow_pickle=False) as obs,
        np.load(DERIVED / "cohort-pixels.npz", allow_pickle=False) as cohort,
        np.load(DERIVED / "qlp.npz", allow_pickle=False) as qlp,
    ):
        for p in selected(folder).itertuples():
            name = label(p.sector, p.sign)
            t, f, ref, sky, n, q = obs[name + "_light"].T
            key = f"t{TIC}_s{p.sector}"
            df = obs[name + "_stamp"] - obs[name + "_model"]
            ap = obs[f"s{p.sector}_aperture"]
            center, base = local(t, p.btjd)
            if (center.sum(), base.sum()) != (7, 36):
                raise ValueError("Window has gaps")
            # Linear background interpolation on two symmetric windows.
            image = np.mean(df[center], axis=0) - np.mean(df[base], axis=0)
            deep = cohort[key + "_deep"].astype(float)
            norm = deep[ap].sum()
            y, x = np.indices(image.shape)
            refxy = centroid(deep)
            xy = centroid(image * p.sign)
            radius = np.hypot(x - refxy[0], y - refxy[1])
            use = radius < 4.75
            target = deep / norm
            kern = np.column_stack(
                [np.ones(use.sum()), target[use], *(a[use] for a in np.gradient(target))]
            )
            coef = solve(kern, image[use])
            predicted = kern @ coef
            shape_corr = np.corrcoef(target[use], image[use])[0, 1]
            norm_f = np.median(cohort[key + "_series"][:, 1])
            delta = (f - ref) * 1.0e3 / norm_f
            shift, r = clock_fit(t, f, ref, p.btjd)
            nqlp, dqlp, tq, dfq = archived(p, qlp[key], m)
            qtimes = np.interp(t, tq, dfq, left=np.nan, right=np.nan)
            qtimes[np.min(abs(t[:, None] - tq[None, :]), axis=1) * DAY > 0.1] = np.nan
            sky_delta = contrast(t, sky, p.btjd)
            residual = 1.0e3 * r / norm_f
            summary.append(
                dict(
                    tic=TIC,
                    sector=p.sector,
                    sign=p.sign,
                    btjd=p.btjd,
                    phase=p.phase,
                    score=p.score,
                    match_min=n.min(),
                    light_ppt=contrast(t, delta, p.btjd),
                    qlp_ppt=dqlp,
                    nqlp=nqlp,
                    sky_e_s=sky_delta,
                    best_shift_s=shift,
                    after_shift_ppt=contrast(t, residual, p.btjd),
                    template_e_s=coef[1],
                    aperture_e_s=image[ap].sum(),
                    correlation=shape_corr,
                    offset_pix=np.linalg.norm(xy - refxy),
                    dx=xy[0] - refxy[0],
                    dy=xy[1] - refxy[1],
                    peak_inside=ap.flat[np.argmax(image * p.sign)],
                    fit_rms_e_s=np.sqrt(np.mean((image[use] - predicted) ** 2)),
                )
            )
            curves.append(
                pd.DataFrame(
                    dict(
                        tic=TIC,
                        sector=p.sector,
                        sign=p.sign,
                        btjd=t,
                        cycle=q,
                        from_peak_min=(t - p.btjd) * 1440,
                        aperture_e_s=f,
                        reference_e_s=ref,
                        sky_e_s=sky,
                        comparisons=n,
                        residual_ppt=delta,
                        after_shift_ppt=residual,
                        qlp_ppt=qtimes,
                    )
                )
            )
            images[name] = image
    data = pd.DataFrame(summary)
    print(
        data[
            [
                "sector",
                "sign",
                "light_ppt",
                "qlp_ppt",
                "best_shift_s",
                "after_shift_ppt",
                "correlation",
                "offset_pix",
                "peak_inside",
            ]
        ]
        .round(3)
        .to_string(index=False)
    )
    write_csv(data, folder / "excess-pixels.csv")
    write_csv(pd.concat(curves, ignore_index=True), folder / "excess-curves.csv")
    # Save the measured maps as rows in detector order.
    records = []
    for name, im in images.items():
        records.extend([dict(event=name, y=j, x=i, value_e_s=im[j, i]) for j, i in np.ndindex(im.shape)])
    write_csv(pd.DataFrame(records), folder / "excess-maps.csv")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--prepare", action="store_true")
    p.add_argument("--out", type=Path)
    a = p.parse_args()
    if a.prepare:
        prepare(a.out or DERIVED)
    else:
        analyze(a.out or RESULTS)
