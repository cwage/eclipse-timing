"""Check whether a single brightness wave of HD 268852 travels between TESS visits."""

import argparse
from dataclasses import dataclass
from pathlib import Path

import numpy as np
import pandas as pd
from astropy.timeseries import LombScargle
from scipy.optimize import minimize_scalar

from .activity import TIC, cycle, design, variables
from .cohort_pixels import forecasts
from .core import RESULTS, table, write_csv
from .orbit import solve
from .oscillation import sincos


@dataclass
class Visit:
    sector: int
    season: int
    t: np.ndarray
    q: np.ndarray
    flux: np.ndarray

    def wave(self, frequency):
        raw = sincos(self.t, frequency)
        return raw - self.q @ (self.q.T @ raw)


def visits(width):
    o = forecasts("extra").loc[TIC]
    result = []
    for sec, t, y, sky in variables(o):
        phase = cycle(o, t)
        ok = abs(phase - 0.5 * np.rint(2 * phase)) > width * o.sigma_phase
        h = design(t[ok], sky[ok], phase[ok], 1 / o.inner_days)[:, :-2]
        q = np.linalg.qr(h, mode="reduced")[0]
        f = 100 * (y[ok] / np.median(y[ok]) - 1)
        season = int(np.searchsorted([13, 39, 69], sec))
        result.append(Visit(int(sec), season, t[ok], q, f - q @ (q.T @ f)))
    return result


def model(group, frequency):
    """Common sine and cosine, with equal total weight per sector."""
    gram = np.zeros((2, 2))
    v = np.zeros(2)
    for s in group:
        x = s.wave(frequency)
        gram += x.T @ x / len(s.t)
        v += x.T @ s.flux / len(s.t)
    b = solve(gram, v)
    return b, b @ v


def best(group):
    dates = np.concatenate([s.t for s in group])
    y = np.concatenate([s.flux for s in group])
    err = np.concatenate([np.full(len(s.t), np.sqrt(len(s.t))) for s in group])
    step = 0.08 / np.ptp(dates)
    freq = np.arange(0.95, 1.4, step)
    ls = LombScargle(dates - 2000.0, y, err)
    power = ls.power(freq)
    picks: list[float] = []
    for i in np.argsort(-power):
        if all(abs(freq[i] - f) > 7 * step for f in picks):
            picks.append(freq[i])
        if len(picks) == 6:
            break

    def cost(z):
        return -model(group, z)[1]

    solutions = [
        minimize_scalar(
            cost,
            method="bounded",
            bounds=(max(0.95, f - 2 * step), min(1.4, f + 2 * step)),
            options={"xatol": 1.0e-10},
        )
        for f in picks
    ]
    selected = min((s for s in solutions if s.success), key=lambda s: s.fun)
    return selected.x, model(group, selected.x)[0]


def evaluate(data, frequency, b):
    base = []
    residual = []
    for s in data:
        pred = s.wave(frequency) @ b
        base.append(np.mean(s.flux**2))
        residual.append(np.mean((s.flux - pred) ** 2))
    return dict(
        n_sectors=len(data),
        n_improved=int(np.sum(np.array(residual) < base)),
        rms_before=np.sqrt(np.mean(base)),
        rms_after=np.sqrt(np.mean(residual)),
        gain_pct=100 * (1 - np.mean(residual) / np.mean(base)),
    )


def run(folder):
    yearly = []
    monthly = []
    fits = table("activity-periods", RESULTS)
    for mask in [4, 3, 5]:
        samples = visits(mask)
        for omit in [0, 1, 2, 3]:
            train = [s for s in samples if s.season != omit]
            test = [s for s in samples if s.season == omit]
            f, b = best(train)
            r = evaluate(test, f, b)
            s = evaluate(train, f, b)
            yearly.append(
                dict(
                    mask_sigma=mask,
                    omitted_season=omit,
                    first_sector=test[0].sector,
                    last_sector=test[-1].sector,
                    frequency_day=f,
                    period_h=24 / f,
                    amplitude_pct=np.linalg.norm(b),
                    sine=b[0],
                    cosine=b[1],
                    training_gain_pct=s["gain_pct"],
                    **r,
                )
            )
            print("season", mask, omit, round(24 / f, 4), "h", round(r["gain_pct"], 2), "%", flush=True)
        for a, d in zip(samples[:-1], samples[1:], strict=True):
            gap = np.median(d.t) - np.median(a.t)
            if gap > 45:
                continue
            f = fits[(fits.mask_sigma == mask) & (fits.sector == a.sector)].iloc[0].peak_day
            b, _ = model([a], f)
            r = evaluate([d], f, b)
            monthly.append(
                dict(
                    mask_sigma=mask,
                    from_sector=a.sector,
                    to_sector=d.sector,
                    gap_days=gap,
                    frequency_day=f,
                    amplitude_pct=np.linalg.norm(b),
                    **r,
                )
            )
    write_csv(pd.DataFrame(yearly), folder / "activity-seasons.csv")
    write_csv(pd.DataFrame(monthly), folder / "activity-transfer.csv")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out", type=Path, default=RESULTS)
    run(p.parse_args().out)
