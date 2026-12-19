"""Use the rate of change of a TESS-only delay to predict motions in held-out spectra."""

import argparse
from pathlib import Path

import numpy as np
import pandas as pd

from . import line_templates as calcium
from .core import DAY, DERIVED, PRIMARY, RESULTS, C, table, write_csv
from .free_compare import candidates, components
from .free_kepler import TAU
from .free_period import PIVOT, fit, line, sample, weights
from .orbit import kepler
from .spectra import WAVE, Spectra
from .spectral_tests import blocks


def velocity(p, t):
    """c times the derivative of the periodic delay with respect to emission time."""
    e = p.ecc
    n = TAU / p.period_d
    u = kepler(n * t + p.phase_rad, e)
    per_day = n * (p.sin_s * np.cos(u) - p.cos_s * np.sin(u)) / (1 - e * np.cos(u))
    return C * per_day / (DAY + p.trend_s_per_kd / 1000)


def phase_speed(p, t, inner, epoch):
    """Invert arrival = reference date + linear correction + delay, all in BTJD."""
    tick = t - PIVOT
    for _ in range(5):
        tick = t - PIVOT - sum(components(p, tick)) / DAY
    if np.max(np.abs(tick + PIVOT + sum(components(p, tick)) / DAY - t)) > 1e-9:
        raise ArithmeticError("Arrival time inversion failed")
    cycle = (tick + PIVOT - epoch) / inner
    return -np.sin(TAU * cycle), velocity(p, tick)


def clocks(events, tic, folder, t):
    d = sample(events, tic)
    q = events[(events.tic == tic) & (events.cycle % 1 == 0)].sort_values("cycle")
    inner, epoch = np.polyfit(q.cycle, d.t + PIVOT, 1)
    b = fit(line(d.t.to_numpy()), d.y.to_numpy(), weights(d))[0]
    short = (t - epoch - (b[0] + b[1] * (epoch - PIVOT) / 1000) / DAY) / (
        inner * (1 + b[1] / (1000 * DAY))
    )
    yield "linear", -np.sin(TAU * short), np.zeros(len(t)), 0.0
    for key, p in candidates(folder, tic):
        wave, speed = phase_speed(p, t, inner, epoch)
        yield key, wave, speed, 1.0
        if not key.endswith("-other"):
            yield key + "-reverse", wave, speed, -1.0
            yield key + "-zero", wave, speed, 0.0


def variants(sp, flags):
    if not np.array_equal(sp.transit, flags.transit_id.astype("int64")):
        raise ValueError("Unmatched broadening flags")
    for name in ("base", "small", "large", "weak", "strong"):
        yield name, *calcium.VARIANTS[name], np.ones(len(sp.t), dtype=bool)
    valid = flags.valid.to_numpy()
    yield "valid", 300, 1.0, valid
    if any(valid & flags.width_outlier.to_numpy()):
        yield "trim", 300, 1.0, valid & ~flags.width_outlier.to_numpy()


def evaluate(d, dates, alpha, penalty):
    """Fit the empirical line shapes only on the other five time intervals."""
    hold = np.full(len(dates), np.nan)
    flux = np.empty_like(d.data)
    fits = []
    for group in np.unique(dates):
        test = dates == group
        p, coeff = calcium.fit(d.subset(~test), "timing", alpha, penalty)
        if p[1] != alpha:
            raise ValueError("The predicted velocity changed")
        sample_test = d.subset(test)
        signal, hold[test] = calcium.predict(sample_test, "timing", p, coeff)
        residual = sample_test.residualize((sample_test.data - signal)[..., None])[..., 0]
        # Add the fitted local background to put the two predictions on the observed flux scale.
        flux[:, test] = 1 - sample_test.data + residual
        fits.append(
            dict(
                group=group,
                n=test.sum(),
                fast_k=p[0],
                slow_scale=p[2] if np.ptp(d.v) else np.nan,
                sse=hold[test].sum(),
            )
        )
    if not np.isfinite(hold).all():
        raise ValueError("A transit was not scored")
    return hold, fits, flux


def multipliers(d, dates, penalty):
    """Diagnostic added after comparing the fixed predictions. Let both speeds scale."""
    for group in np.r_[-1, np.unique(dates)]:
        test = dates == group
        # In the outer model both multipliers are fitted. Only timing and reverse use alpha.
        p, coeff = calcium.fit(d.subset(~test), "outer", 1.0, penalty)
        score = calcium.predict(d.subset(test), "outer", p, coeff)[1] if test.any() else None
        yield dict(
            omit=group,
            training=(~test).sum(),
            fast_k=p[0],
            pair_scale=p[1],
            slow_scale=p[2],
            sse=score.sum() if score is not None else np.nan,
        )


def analyze(events, tic, folder):
    sp = Spectra.load(tic)
    flags = table("width-quality", DERIVED)
    dates = blocks(sp.t)
    models = list(clocks(events, tic, folder, sp.t))
    for variant, window, penalty, keep in variants(sp, flags[flags.tic == tic]):
        tag = dict(tic=tic, variant=variant)
        data = pd.DataFrame(dict(**tag, btjd=sp.t[keep], transit_id=sp.transit[keep], group=dates[keep]))
        folds: list[dict] = []
        factors: list[dict] = []
        profiles = pd.DataFrame()
        for name, wave, speed, alpha in models:
            d = calcium.prepare(sp, wave, speed, window).subset(keep)
            score, fits, flux = evaluate(d, dates[keep], alpha, penalty)
            data[name] = score
            if variant == "base" and name in ("ellipse", "ellipse-other"):
                line_index, row, col = indices = np.nonzero(d.weight > 0)
                if profiles.empty:
                    profiles = pd.DataFrame(
                        dict(
                            tic=tic,
                            transit_id=sp.transit[row],
                            line=line_index + 1,
                            nm=WAVE[d.index[line_index, col]],
                            flux=1 - d.data[indices],
                            weight=d.weight[indices],
                        )
                    )
                profiles[name] = flux[indices]
            if name in ("ellipse", "sine", "sine-other", "ellipse-other"):
                data[name + "_kms"] = speed[keep]
                data[name + "_phase_sine"] = wave[keep]
                factors.extend(
                    dict(**tag, model=name, **p) for p in multipliers(d, dates[keep], penalty)
                )
            folds.extend(dict(**tag, model=name, **p) for p in fits)
        print(tic, variant, {k: round(float(data[k].sum()), 4) for k, *_ in models}, flush=True)
        yield data, pd.DataFrame(folds), pd.DataFrame(factors), profiles


def run(folder, out):
    events = table("events", DERIVED)
    results = [row for tic in PRIMARY for row in analyze(events, tic, folder)]
    names = ("spectra", "folds", "speed", "lines")
    for name, data in zip(names, zip(*results, strict=True), strict=True):
        write_csv(
            pd.concat([d for d in data if len(d)], ignore_index=True), out / f"free-period-{name}.csv"
        )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--fits", type=Path, default=RESULTS)
    parser.add_argument("--out", type=Path, default=RESULTS)
    args = parser.parse_args()
    run(args.fits, args.out)
