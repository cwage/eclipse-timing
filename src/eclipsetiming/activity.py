"""Follow the changing out-of-eclipse light of HD 268852 at the detector."""

import argparse
from pathlib import Path

import numpy as np
import pandas as pd
from astropy.timeseries import LombScargle
from scipy.optimize import minimize_scalar

from .cohort_forecast import prediction
from .cohort_pixels import forecasts
from .core import DAY, DERIVED, RESULTS, table, write_csv
from .orbit import rms, solve
from .oscillation import sincos
from .tess import centroid, extract

TIC = 30407196


def cycle(o, t):
    k = (t - o.epoch_btjd) / o.inner_days
    return k - prediction(o, k) / (o.inner_days * DAY)


def design(t, sky, q, frequency):
    u = (t - t.mean()) / 15
    b = (sky - np.mean(sky)) / np.std(sky)
    return np.column_stack(
        [
            np.ones_like(t),
            u,
            u * u,
            b,
            np.cos(4 * np.pi * q),
            np.sin(4 * np.pi * q),
            sincos(t, frequency),
        ]
    )


def fit(o, t, f, sky, width=4):
    phase = cycle(o, t)
    use = abs(phase - 0.5 * np.rint(2 * phase)) > width * o.sigma_phase
    t, sky, q = t[use], sky[use], phase[use]
    y = 100 * (f[use] / np.median(f[use]) - 1)
    fixed = design(t, sky, q, 1 / o.inner_days)
    nuisance = fixed[:, :-2]
    detrended = y - nuisance @ solve(nuisance, y)

    def cost(freq):
        x = design(t, sky, q, freq)
        return rms(y - x @ solve(x, y))

    rate = np.arange(0.95, 1.4001, 0.001)
    power = LombScargle(t - t.mean(), detrended).power(rate)
    # Refit all terms simultaneously near each of the strongest distinct peaks.
    picks: list[float] = []
    for i in np.argsort(-power):
        if all(abs(rate[i] - z) > 0.6 / np.ptp(t) for z in picks):
            picks.append(rate[i])
        if len(picks) == 3:
            break
    trials = [
        minimize_scalar(
            cost,
            bounds=(max(0.95, p - 0.005), min(1.40, p + 0.005)),
            method="bounded",
            options={"xatol": 1.0e-8},
        )
        for p in picks
    ]
    best = min((sol for sol in trials if sol.success), key=lambda sol: sol.fun)
    if best.fun > cost(1 / o.inner_days):
        freq = 1 / o.inner_days
    else:
        freq = best.x
    x = design(t, sky, q, freq)
    b = solve(x, y)
    delta = freq - 1 / o.inner_days
    row = dict(
        mask_sigma=width,
        retained=len(t),
        peak_day=freq,
        period_days=1 / freq,
        semi_pct=np.linalg.norm(b[-2:]),
        duration_days=np.ptp(t),
        drift_cycles=delta * np.ptp(t),
        baseline_pct=rms(detrended),
        orbital_rms_pct=cost(1 / o.inner_days),
        free_rms_pct=cost(freq),
    )
    return row, use, x


def variables(o):
    with np.load(DERIVED / "extra-pixels.npz", allow_pickle=False) as z:
        for v in table("extra-visits", DERIVED).itertuples():
            if v.tic != TIC or v.kept < 7:
                continue
            t, f, sky = z[f"t{TIC}_s{v.sector}_series"].T
            yield v.sector, t, f, sky


def pixels(folder):
    o = forecasts("extra").loc[TIC]
    results = []
    images = {}
    with np.load(DERIVED / "extra-pixels.npz", allow_pickle=False) as z:
        for sec, t, f, sky in variables(o):
            row, use, x = fit(o, t, f, sky)
            _, data = extract(TIC, sec, o)
            if data is None:
                raise ValueError("Missing detector pixels")
            ok = data.use[:, 0].copy()
            if not np.array_equal(data.t[ok], t) or not np.array_equal(data.flux[ok, 0], f):
                raise ValueError("Exposure selection changes")
            ok[ok] = use
            pix = data.pixels[ok]
            coef = np.linalg.pinv(x)[-2:]
            vector = coef @ f[use]
            components = np.tensordot(coef, pix, axes=(1, 0))
            amp = np.hypot(*components)
            im = np.tensordot(vector / np.linalg.norm(vector), components, axes=(0, 0))
            loss = z[f"t{TIC}_s{sec}_deep"]
            ap = data.aperture
            images[f"s{sec}_inphase"] = im
            images[f"s{sec}_amplitude"] = amp
            results.append(
                dict(
                    tic=TIC,
                    sector=sec,
                    frequency=row["peak_day"],
                    strong_inside=bool(ap.flat[np.nanargmax(amp)]),
                    positive_inside=bool(ap.flat[np.nanargmax(im)]),
                    target_pix=np.linalg.norm(centroid(im) - [data.x, data.y]),
                    eclipse_pix=np.linalg.norm(centroid(im) - centroid(loss)),
                    corr_ap=np.corrcoef(im[ap], loss[ap])[0, 1],
                    tight_pct=100
                    * np.linalg.norm(coef @ data.flux[ok, 1])
                    / np.median(data.flux[ok, 1]),
                    normal_pct=row["semi_pct"],
                    wide_pct=100 * np.linalg.norm(coef @ data.flux[ok, 2]) / np.median(data.flux[ok, 2]),
                )
            )
            print(sec, round(row["period_days"], 6), round(results[-1]["eclipse_pix"], 3))
    write_csv(pd.DataFrame(results), folder / "activity-position.csv")
    path = folder / "activity-images.npz"
    if not path.exists():
        with path.open("xb") as stream:
            np.savez_compressed(stream, allow_pickle=False, **images)
    else:
        with np.load(path, allow_pickle=False) as d:
            if set(d.files) != set(images) or any(
                not np.array_equal(d[k], im, equal_nan=True) for k, im in images.items()
            ):
                raise ValueError("Changed modulation image")


def run(folder):
    o = forecasts("extra").loc[TIC]
    rows = []
    for sec, t, f, sky in variables(o):
        for width in [4, 3, 5]:
            row, _, _ = fit(o, t, f, sky, width)
            rows.append(dict(tic=TIC, sector=sec, btjd=np.median(t), **row))
    d = pd.DataFrame(rows)
    print(
        d.groupby("mask_sigma")[
            ["period_days", "semi_pct", "drift_cycles", "orbital_rms_pct", "free_rms_pct"]
        ].median()
    )
    write_csv(d, folder / "activity-periods.csv")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--prepare", action="store_true")
    p.add_argument("--out", type=Path)
    args = p.parse_args()
    if args.prepare:
        pixels(args.out or DERIVED)
    else:
        run(args.out or RESULTS)
