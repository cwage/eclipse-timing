"""Check the flexibility of the extra orbital parameters on the measured sampling."""

import argparse
from pathlib import Path

import numpy as np
import pandas as pd

from .core import DERIVED, PRIMARY, RESULTS, table, write_csv
from .free_kepler import MAX_E, TAU, coarse, ellipse, optimize_seeds, refine
from .free_period import GRID, Scan, sample, weights
from .free_window import EXTRA, SEED, noise
from .orbit import kepler

FREQUENCY = GRID[::10]
DRAWS = 128


def limits(d):
    es = np.arange(1, 10) / 10
    bank, e, phase, _ = coarse(d, FREQUENCY, es, 20)
    for limit in (0.2, 0.4, 0.6, 0.7, 0.8, 0.9):
        keep = e <= limit
        candidates, failed = optimize_seeds(d, FREQUENCY, bank[:, keep, 0], e[keep], phase[keep], limit)
        best = candidates[0]
        alternative = next(p for p in candidates[1:] if abs(p["period_d"] / best["period_d"] - 1) > 0.10)
        yield dict(
            limit=limit,
            failed=failed,
            **best,
            other_d=alternative["period_d"],
            other_rms_s=alternative["rms_s"],
        )


def trial_seeds(d, y):
    """For each trial, locate the best shape at each frequency before continuous refinement."""
    freq = FREQUENCY
    e = np.r_[0.0, np.repeat([0.15, 0.30, 0.45, 0.60, MAX_E], 20)]
    phase = np.r_[0.0, np.tile(np.arange(20) * TAU / 20, 5)]
    t = d.t.to_numpy()
    w = weights(d)
    gain = np.empty((len(freq), y.shape[1]))
    best = np.empty_like(gain, dtype=int)
    for start in range(0, len(freq), 12):
        f = freq[start : start + 12]
        m = TAU * f[:, None, None] * t + phase[None, :, None]
        u = kepler(m, e[None, :, None])
        scan = Scan(t, w, np.repeat(f, len(e)), phase=u.reshape(-1, len(t)))
        ss = scan.gain(y).reshape(len(f), len(e), -1)
        gain[start : start + len(f)] = ss.max(axis=1)
        best[start : start + len(f)] = ss.argmax(axis=1)
    for j in range(y.shape[1]):
        i = gain[:, j].argmax()
        alt = np.abs(freq[i] / freq - 1) > 0.10
        k = np.argmax(np.where(alt, gain[:, j], -np.inf))
        yield [(freq[idx], e[best[idx, j]], phase[best[idx, j]]) for idx in (i, k)]


def perturb(d, tic, model):
    """Condition on the best timing-only ellipse, and draw fresh errors with the same sampling."""
    rng = np.random.default_rng([SEED, tic, 2])
    a = ellipse(d.t.to_numpy(), 1 / model.period_d, model.ecc, model.phase_rad)
    clean = a[:, 2:] @ [model.cos_s, model.sin_s]
    draws = clean[:, None] + np.hstack([noise(d, rng, DRAWS, rms) for rms in EXTRA])
    for j, seeds in enumerate(trial_seeds(d, draws)):
        trial = d.assign(y=draws[:, j])
        fitted = [refine(trial, *start) for start in seeds]
        success = [p for p in fitted if p is not None]
        if not success:
            raise ValueError("No simulated fit converged")
        p = min(success, key=lambda row: row["rms_s"])
        yield dict(
            tic=tic,
            sector_noise_s=EXTRA[j // DRAWS],
            trial=j % DRAWS,
            failed=2 - len(success),
            injected_d=model.period_d,
            injected_e=model.ecc,
            period_d=p["period_d"],
            ecc=p["ecc"],
            near=abs(p["period_d"] / model.period_d - 1) <= 0.1,
            rms_s=p["rms_s"],
            high_e=p["high_e"],
        )


def run(out):
    events = table("events", DERIVED)
    fitted = table("free-period-ellipses", out)
    checks, draws = [], []
    for tic in PRIMARY:
        d = sample(events, tic)
        for row in limits(d):
            checks.append(dict(tic=tic, **row))
            print(
                tic,
                row["limit"],
                round(row["period_d"], 3),
                round(row["ecc"], 4),
                round(row["rms_s"], 3),
                flush=True,
            )
        model = fitted[(fitted.tic == tic) & (fitted.omit == -1) & (fitted["rank"] == 1)].iloc[0]
        draws.extend(perturb(d, tic, model))
    tests = pd.DataFrame(draws)
    print(tests.groupby(["tic", "sector_noise_s"])[["near", "high_e", "failed"]].sum())
    write_csv(pd.DataFrame(checks), out / "free-period-limits.csv")
    write_csv(tests, out / "free-period-draws.csv")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=RESULTS)
    run(parser.parse_args().out)
