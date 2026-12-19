"""Add artificial faint spectra to actual LAMOST and Gaia data and refit the shifts."""

import argparse
from dataclasses import replace
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.ndimage import gaussian_filter1d

from .core import DERIVED, RESULTS, C, table, targets, write_csv
from .hi_fetch import TIC
from .hi_mrs_controls import GRID
from .hi_mrs_profile import REF, SMOOTH, R, fit, pattern
from .hi_mrs_response import adjusted, reference_set
from .hi_mrs_search import (
    MAIN,
    WIDTH,
    blocks,
    context,
    curve,
    get_spectra,
    search,
    subsets,
    velocity_grid,
)
from .hi_rvs_search import RVS, Spectra, geometry, score, spectra
from .spectra import WAVE

TESTS = [(MAIN, WIDTH), ("t4200z0", 30)]
KGRID = [100, 155, 210]
FRACTIONS = [0.003, 0.01, 0.02]


def add_signal(wave, flux, spec, v, fraction):
    """Fraction is local mean light in the new mixture. Native flux units."""
    vel = C * np.log(wave)
    x, y = spec
    smooth = gaussian_filter1d(flux, SMOOTH / np.median(np.diff(vel)))
    return (1 - fraction) * flux + fraction * smooth * (1 - np.interp(vel - v, x, y))


def inject_mrs(obs, raw, spec, k, fraction):
    frame = obs.copy()
    data = {key: arr.copy() for key, arr in raw.items()}
    v = velocity_grid(frame, np.array([k]))[0]
    for i, row in enumerate(frame.itertuples()):
        for a in "BR":
            arr = data[f"{a}{row.lmjm}"]
            arr[1] = add_signal(arr[0], arr[1], spec[a], v[i], fraction)
            frame.loc[i, a] = fit(arr, a, REF, R)["rv"]
    return frame, data


def mrs_estimates(obs, data):
    groups = list(blocks(obs, data))
    st = search(obs, groups, ks=GRID)
    return {arm: curve(st, use) for arm, use in subsets(groups)}


def g_estimates(obs, sp):
    align = obs.measured.to_numpy()
    f, s = score(spectra(sp, align), obs, GRID, align)
    return {"G": (f / 100, s)}


def details(case, key, width, k, fraction, base, values):
    j = np.flatnonzero(GRID == k).item()
    for arm, (f, s) in values.items():
        orig = base[arm][0]
        winner = s.argmax()
        yield dict(
            dataset=case,
            arm=arm,
            injected_template=key,
            injected_width=width,
            injected_k=k,
            injected_pct=100 * fraction,
            baseline_pct=100 * orig[j],
            found_pct=100 * f[j],
            incremental_pct=100 * (f[j] - orig[j]),
            recovery=(f[j] - orig[j]) / fraction,
            peak_k=GRID[winner],
            near=abs(GRID[winner] - k) <= 20,
            peak=s[winner],
        )


def mrs_check():
    obs = context()
    raw = get_spectra()
    refs = list(reference_set(table("hi-mrs-field", DERIVED)))
    before = mrs_estimates(obs, raw)
    corrected = mrs_estimates(obs, adjusted(obs, raw, refs))
    for key, width in TESTS:
        spec = {a: pattern(a, key, width) for a in "BR"}
        for k in KGRID:
            for f in FRACTIONS:
                frame, data = inject_mrs(obs, raw, spec, k, f)
                yield from details("LAMOST", key, width, k, f, before, mrs_estimates(frame, data))
                clean = adjusted(frame, data, refs)
                yield from details("field", key, width, k, f, corrected, mrs_estimates(frame, clean))


def gaia_check():
    sp = Spectra.load(TIC)
    obs = geometry(targets().loc[TIC], sp)
    before = g_estimates(obs, sp)
    for key, width in TESTS:
        spec = pattern("G", key, width, RVS)
        for k in KGRID:
            v = velocity_grid(obs, np.array([k]))[0]
            for f in FRACTIONS:
                injected = sp.flux.copy()
                for i, row in enumerate(sp.flux):
                    mask = np.isfinite(row)
                    flux = np.interp(WAVE, WAVE[mask], row[mask])
                    part = add_signal(WAVE * 10, flux, spec, v[i], f)
                    injected[i, mask] = part[mask]
                yield from details(
                    "Gaia", key, width, k, f, before, g_estimates(obs, replace(sp, flux=injected))
                )


def run(out):
    df = pd.DataFrame(list(gaia_check()) + list(mrs_check()))
    print(
        df.groupby(["dataset", "arm", "injected_pct"])[["near", "recovery"]]
        .agg({"near": "sum", "recovery": ["min", "median", "max"]})
        .round(2)
    )
    write_csv(df, out / "hi-mrs-injections.csv")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out", type=Path, default=RESULTS)
    run(p.parse_args().out)
