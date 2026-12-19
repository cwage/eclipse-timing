"""Vary phase and period of the weaker signal on a common velocity grid."""

import argparse
from dataclasses import replace
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.optimize import minimize
from scipy.signal import find_peaks

from .core import AU, DAY, PRIMARY, RESULTS, targets, write_csv
from .hi_slow import positive, setup
from .hi_slow_dates import Library
from .hi_slow_fit import phase
from .orbit import gaia_days, kepler

FREQUENCY = np.linspace(1 / 3000.0, 1 / 100.0, 1201)
PHASE = np.arange(64) / 64.0


def unit(turn, e=0.0, omega=0.0):
    if e == 0:
        return np.cos(turn * 2 * np.pi + omega)
    a = kepler(turn * 2 * np.pi, e)
    return (np.cos(omega) * (1 - e**2) * np.cos(a) - np.sin(omega) * np.sqrt(1 - e**2) * np.sin(a)) / (
        1 - e * np.cos(a)
    )


def shape(o, s):
    p = o.period
    w = np.radians(o.arg_periastron) + (np.pi if s.B < 0 else 0.0)
    amp = (
        abs(s.B)
        * o.semi_major_axis
        / o.parallax
        * AU
        * np.sin(np.radians(o.inclination))
        * 2
        * np.pi
        / (p * DAY * np.sqrt(1 - o.eccentricity**2))
    )
    t = gaia_days(s.t)
    mid = t.mean()
    phi = ((mid - o.t_periastron) / p) % 1.0
    pars = (o.eccentricity, w, amp)
    if not np.allclose(amp * unit((t - mid) / p + phi, *pars[:2]), s.B * s.slow):
        raise ValueError("Incorrect velocity convention")
    return t - mid, phi, pars


def fast_track(s, mode):
    if mode == "calcium":
        return s, True
    if mode == "none":
        return s, False
    if mode == "short":
        k = 55.0 if s.tic == PRIMARY[0] else 100.0
        return replace(s, fast=k * phase(s)), True
    raise ValueError(mode)


def sweep(s, fast, t, e, w, amp):
    bank = Library(s, np.arange(-40.0, 40.001, 0.125), fast=fast)
    results = []
    for j in range(0, len(FREQUENCY), 40):
        grid = FREQUENCY[j : j + 40]
        turns = t[None, None, :] * grid[:, None, None] + PHASE[None, :, None]
        v = amp * unit(turns.reshape(-1, len(t)), e, w)
        gain = bank.nearest(v).reshape(len(grid), len(PHASE))
        best = gain.argmax(axis=1)
        results.append(
            pd.DataFrame(
                dict(
                    frequency=grid,
                    period=1 / grid,
                    phase=PHASE[best],
                    gain=gain[np.arange(len(grid)), best],
                )
            )
        )
    return pd.concat(results, ignore_index=True)


def optim(s, fast, t, pars, d):
    e, w, amp = pars
    y = s.data.project(s.data.depth)
    a = s.mapped(0, s.fast) if fast else np.zeros_like(y)
    null = positive(y, a, np.zeros_like(a))[2]

    def loss(p):
        period = 1000 / p[0]
        shift = p[1]
        size = amp if len(p) < 3 else p[2]
        return null - positive(y, a, s.mapped(1, size * unit(t / period + shift, e, w)))[2]

    peaks = np.r_[d.gain.idxmax(), find_peaks(d.gain.to_numpy(), distance=28)[0]]
    candidates = d.iloc[np.unique(peaks)].nlargest(6, "gain")
    for j, r in enumerate(candidates.itertuples()):
        init = [r.frequency * 1000, r.phase]
        ranges = [
            (max(FREQUENCY[0] * 1000, init[0] - 0.1), min(FREQUENCY[-1] * 1000, init[0] + 0.1)),
            (init[1] - 0.08, init[1] + 0.08),
        ]
        for free in [False, True]:
            if free:
                init.append(amp)
                ranges.append((2.0, 45.0))
            opt = minimize(
                loss, init, method="Powell", bounds=ranges, options={"xtol": 1.0e-6, "ftol": 1.0e-8}
            )
            if not opt.success:
                raise ValueError("No period refinement")
            q = opt.x if loss(opt.x) < loss(init) else init
            yield dict(
                peak=j,
                free=free,
                period=1000 / q[0],
                phase=q[1] % 1.0,
                size=q[2] if free else amp,
                gain=-loss(q),
            )


def datasets(s):
    yield "all", s
    if s.tic == PRIMARY[0]:
        yield "omit3", s.window(s.regions != 3)
        yield "iron", s.window(abs(s.wave - 869.175) < 0.25, 1)


def run(out):
    scans = []
    maxima = []
    for tic in PRIMARY:
        o = targets().loc[tic]
        series = setup(tic, source="calcium")
        t, phi, orbit = shape(o, series)
        for name, sub in datasets(series):
            for mode in ["calcium", "short", "none"]:
                s, fast = fast_track(sub, mode)
                for kind, pars in [("orbit", orbit), ("sine", (0.0, 0.0, 20.0))]:
                    info = dict(
                        tic=tic,
                        case=name,
                        fast=mode,
                        kind=kind,
                        expected=o.period,
                        expected_phi=phi if kind == "orbit" else np.nan,
                    )
                    d = sweep(s, fast, t, *pars)
                    r = pd.DataFrame(optim(s, fast, t, pars, d))
                    print(
                        tic,
                        name,
                        mode,
                        kind,
                        r[~r.free].nlargest(1, "gain")[["period", "gain"]].to_numpy().round(3),
                        flush=True,
                    )
                    scans.append(d.assign(**info))
                    maxima.append(r.assign(**info))
    write_csv(pd.concat(scans, ignore_index=True), out / "hi-slow-period.csv")
    write_csv(pd.concat(maxima, ignore_index=True), out / "hi-slow-peaks.csv")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out", type=Path, default=RESULTS)
    run(p.parse_args().out)
