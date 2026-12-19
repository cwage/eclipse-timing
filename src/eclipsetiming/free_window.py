"""Rescan artificial eclipse delays on the actual TESS cycles and observing gaps."""

import argparse
from pathlib import Path

import numpy as np
import pandas as pd

from .core import DERIVED, PRIMARY, RESULTS, table, write_csv
from .free_period import GRID, Scan, line, sample, search, wave, weights

SEED = 20261219
TRIALS = 4096
EXTRA = (0, 30, 60)
INJECTED = np.arange(100, 3001, 100)
AMPLITUDES = (300, 600)
PHASES = 128


def noise(d, rng, n, jitter):
    """Circular pairs of adjacent residuals plus one Gaussian offset per sector."""
    draws = np.empty((len(d), n))
    for i in d.groupby("sector").indices.values():
        t = d.t.to_numpy()[i]
        y = d.y.to_numpy()[i]
        design = line(t)
        residual = y - design @ np.linalg.lstsq(design, y, rcond=None)[0]
        res = residual * np.sqrt(len(i) / (len(i) - 2))
        first = rng.integers(len(i), size=((len(i) + 1) // 2, n))
        pair = np.stack((first, (first + 1) % len(i)), axis=1).reshape(-1, n)
        draws[i] = res[pair[: len(i)]] + rng.normal(0, jitter, size=n)
    return draws


def near(trial, period):
    return np.abs(trial / period - 1) <= 0.10


def stress(d, tic, scan, peaks):
    rng = np.random.default_rng([SEED, tic])
    best, alternative = peaks[:2]
    y = d.y.to_numpy()
    actual = np.sqrt(scan.gain(y).max())
    for jitter in EXTRA:
        errors = noise(d, rng, TRIALS, jitter)
        for name, ref in [("linear", None), ("best", best), ("alternative", alternative)]:
            source = np.nan
            signal = np.zeros(len(d))
            if ref is not None:
                source = ref["period_d"]
                signal = wave(d.t.to_numpy(), 1 / source)[:, 2:] @ np.array([ref["cos_s"], ref["sin_s"]])
            periods, gain, base = scan.trials(errors + signal[:, None])
            yield dict(
                tic=tic,
                sector_noise_s=jitter,
                source=name,
                injected_d=source,
                trials=TRIALS,
                best_d=best["period_d"],
                alternative_d=alternative["period_d"],
                near_best=near(periods, best["period_d"]).sum(),
                near_alternative=near(periods, alternative["period_d"]).sum(),
                observed_gain_s=actual,
                as_strong=(np.sqrt(gain) >= actual).sum(),
                gain_95_s=np.quantile(np.sqrt(gain), 0.95),
                gain_max_s=np.sqrt(gain.max()),
                rms_med_s=np.median(np.sqrt(np.maximum(0, base - gain))),
                recovered_10_d=np.quantile(periods, 0.10),
                recovered_50_d=np.median(periods),
                recovered_90_d=np.quantile(periods, 0.90),
            )


def injections(d, tic, scan, best):
    rng = np.random.default_rng([SEED, tic, 1])
    t = d.t.to_numpy()
    periods = np.repeat(INJECTED, PHASES)
    phase = rng.uniform(0, 2 * np.pi, size=len(periods))
    shapes = np.sin(2 * np.pi * t[:, None] / periods + phase)
    for jitter in EXTRA:
        errors = noise(d, rng, len(periods), jitter)
        for amplitude in AMPLITUDES:
            fit, gain, base = scan.trials(errors + amplitude * shapes)
            for p in INJECTED:
                j = periods == p
                est = fit[j]
                yield dict(
                    tic=tic,
                    sector_noise_s=jitter,
                    amplitude_s=amplitude,
                    injected_d=p,
                    trials=PHASES,
                    recovered=near(est, p).sum(),
                    near_best=near(est, best["period_d"]).sum(),
                    near_best_as_close=(
                        near(est, best["period_d"])
                        & (np.maximum(0, base[j] - gain[j]) <= best["rms_s"] ** 2)
                    ).sum(),
                    median_d=np.median(est),
                )


def run(out):
    events = table("events", DERIVED)
    checks, grid = [], []
    for tic in PRIMARY:
        d = sample(events, tic)
        peaks, _ = search(d)
        # The simulations repeat the full frequency range on every fifth grid point.
        scan = Scan(d.t.to_numpy(), weights(d), GRID[::5])
        checks.extend(stress(d, tic, scan, peaks))
        grid.extend(injections(d, tic, scan, peaks[0]))
    scores = pd.DataFrame(checks)
    write_csv(scores, out / "free-period-stress.csv")
    write_csv(pd.DataFrame(grid), out / "free-period-injections.csv")
    print(
        scores[
            [
                "tic",
                "sector_noise_s",
                "source",
                "trials",
                "near_best",
                "near_alternative",
                "as_strong",
                "gain_max_s",
                "observed_gain_s",
            ]
        ]
        .round(2)
        .to_string(index=False)
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=RESULTS)
    run(parser.parse_args().out)
