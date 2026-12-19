"""Conditional light-time scale and velocity checks for the two well-sampled clocks."""

import argparse
from pathlib import Path

import numpy as np
import pandas as pd
from astropy.constants import GM_sun
from scipy.optimize import brentq

from .core import AU, DAY, DERIVED, PRIMARY, RESULTS, C, table, targets, write_csv
from .orbit import rms, solve
from .spectra import Spectra, ca_velocity, clock
from .spectral_tests import blocks

# IAU nominal solar mass parameter in km^3/s^2.
SOLAR = GM_sun.to_value("km3/s2")


def mass_function(projected_au, period):
    """m3^3 sin^3 i / (m12 + m3)^2 in solar units for AU and days."""
    return (2 * np.pi / (period * DAY)) ** 2 * (projected_au * AU) ** 3 / SOLAR


def companion(f, inc, pair):
    """Solve the positive mass-function branch without a luminosity prior."""
    sine = np.sin(np.deg2rad(inc))
    return brentq(lambda m: m**3 * sine**3 / (pair + m) ** 2 - f, 0.0, 1000.0)


def history(o, timing, draws):
    scale = timing.scale
    w, inc = np.deg2rad([o.arg_periastron, o.inclination])
    photo = o.semi_major_axis / o.parallax
    pair = photo * abs(scale)
    projected = pair * np.sin(inc)
    delay = projected * AU / C * np.sqrt(1 - o.eccentricity**2 * np.cos(w) ** 2)
    k = projected * AU * 2 * np.pi / (DAY * o.period * np.sqrt(1 - o.eccentricity**2))
    f = mass_function(projected, o.period)
    fs = mass_function(draws.projected_au.to_numpy(), draws.wide_period_d.to_numpy())
    flo, fhi = np.quantile(fs, [0.025, 0.975])
    amin, amax = np.quantile(draws.projected_au, [0.025, 0.975])
    return dict(
        tic=o.name,
        scale=scale,
        photo_au=photo,
        pair_au=pair,
        projected_au=projected,
        projected_lo=amin,
        projected_hi=amax,
        light_semi_s=delay,
        k_kms=k,
        function_solar=f,
        function_lo=flo,
        function_hi=fhi,
    )


def scenarios(o, record):
    for inner_mass in (1.0, 2.0, 3.0):
        m3 = companion(record["function_solar"], o.inclination, inner_mass)
        fraction = m3 / (inner_mass + m3)
        # Approximate characteristic times only. Borkovits (2022) eqs. 6 and 7.
        dyn = DAY / (2 * np.pi) * fraction * o.inner_days**2 / o.period / (1 - o.eccentricity**2) ** 1.5
        for sign in [1, -1]:
            # Photocentre lies on the same (+) or opposite (-) side from the eclipsing pair.
            beta = fraction * (1 - sign / abs(record["scale"]))
            yield dict(
                tic=o.name,
                assumed_pair_solar=inner_mass,
                implied_outer_solar=m3,
                fraction_mass=fraction,
                relative_au=record["pair_au"] / fraction,
                direction="same" if sign == 1 else "opposite",
                implied_g_share=beta,
                physical_share=bool(0 <= beta <= 1),
                dyn_scale_s=dyn,
                coplanar_scale_s=0.75 * o.eccentricity * dyn,
            )


def velocities(o, events):
    sp = Spectra.load(o.name)
    phase, v, alpha = clock(o, sp.t, events)
    group = blocks(sp.t)
    x = np.column_stack([np.ones(len(v)), -np.sin(phase), np.cos(phase)])
    for source, y in [("archive", sp.v), ("calcium", ca_velocity(sp.flux))]:
        options = {"none": 0.0, "positive": 1.0, "negative": -1.0, "pair": alpha, "free": None}
        base = np.zeros_like(y)
        for label, a in options.items():
            model = np.column_stack([x, v]) if a is None else x
            response = y if a is None else y - a * v
            residual = np.zeros_like(y)
            for k in np.unique(group):
                test = group == k
                b = solve(model[~test], response[~test])
                residual[test] = response[test] - model[test] @ b
            if label == "none":
                base = residual.copy()
            coefficients = solve(model, response)
            better = np.bincount(group, weights=base**2 - residual**2) > 0
            yield dict(
                tic=o.name,
                source=source,
                assumption=label,
                n=len(y),
                A=coefficients[-1] if a is None else a,
                training_rms_kms=rms(response - model @ coefficients),
                cv_rms_kms=rms(residual),
                blocks_better=better.sum(),
            )


def run(folder):
    timings = table("timing", RESULTS).set_index("tic")
    draws = table("sampling", RESULTS)
    events = table("events", DERIVED)
    out, examples, tests = [], [], []
    for tic in PRIMARY:
        o = targets().loc[tic]
        record = history(o, timings.loc[tic], draws[draws.tic == tic])
        out.append(record)
        examples.extend(scenarios(o, record))
        tests.extend(velocities(o, events))
    for stem, rows in [("light-time", out), ("mass-examples", examples), ("velocity-test", tests)]:
        frame = pd.DataFrame(rows)
        write_csv(frame, folder / f"{stem}.csv")
        print(frame.round(4).to_string(index=False))


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out", type=Path, default=RESULTS)
    run(p.parse_args().out)
