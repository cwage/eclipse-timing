"""Apply the Gaia-only models to HD 108526 in SuperWASP and TIC 360951739 in RAVE."""

import argparse
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.optimize import minimize_scalar

from .core import DAY, DERIVED, PRIMARY, RESULTS, C, table, targets, write_csv
from .gaia_profiles import inputs, objective
from .line_templates import ATOMS, SIGMA
from .orbit import design, orbit, solve, summaries
from .profile_timing import locked, phase
from .rave import interval
from .rave_lines import AIR
from .wasp import check, nightly

HD = 135422623


def fixed_clock(o, s, scale):
    a = design(o, s.cycle)
    b = solve(a[:, :2], s.offset - scale * a[:, 2])
    return np.r_[b, scale]


def wasp(folder):
    objects = targets()
    o = objects.loc[HD]
    archive = table("archive-photometry", DERIVED)
    events = table("events", DERIVED)
    s = summaries(events, HD)
    estimates = table("comparison-profiles", folder)
    p = estimates[(estimates.tic == HD) & (estimates.excluded == -1)].set_index("model")
    corr = archive[archive.source == "WASP"]
    raw = archive[archive.source == "WASP_raw"]
    matched = raw[raw.hjd.isin(corr.hjd)]
    rows = []
    for kind, phot in [("corrected", corr), ("matched_raw", matched), ("raw", raw)]:
        n = (phot.btjd.to_numpy() - o.epoch_btjd) / o.inner_days
        x = design(o, n)
        for drop in [-1, *s.index]:
            use = s if drop < 0 else s.drop(index=drop)
            free = solve(design(o, use.cycle), use.offset)
            for name, alpha in [
                ("tess", free[2]),
                ("one", p.loc["one", "A"]),
                ("outer", p.loc["outer", "A"]),
            ]:
                beta = free if name == "tess" else fixed_clock(o, use, alpha)
                trial = n - (x @ beta) / (DAY * o.inner_days)
                nights, a, b, _ = nightly(phot, o, events, 1, alternative=trial)
                rows.append(
                    dict(tic=HD, sample=kind, omitted=drop, model=name, A=alpha, **check(nights, a, b))
                )
    return pd.DataFrame(rows)


def spectral_prediction(rec, t):
    """Reconstruct coefficients from the frozen Gaia fit, then predict velocities on the RAVE interval."""
    d = inputs(rec.tic, rec.mask == "valid")
    v = np.array(
        [rec.K, rec.A]
        + ([] if rec.model == "one" else [rec.B])
        + [rec.phase_rad, (1 / rec.period - d.peak) * d.span]
    )
    _, _, weights = objective(d, rec.model, v)
    z, path = orbit(targets().loc[rec.tic], t)
    fast = rec.K * np.sin(2 * np.pi * phase(t, rec, z)) + rec.A * path
    shifts = [fast] if rec.model == "one" else [fast, rec.B * path]
    return np.stack(shifts), weights[:, :, 0].reshape(len(CA_REST), len(shifts), -1)


CA_REST = AIR


def fluxes(shifts, weights, resolution):
    blur = C / 2.35482 * np.sqrt(1 / resolution**2 - 1 / 11500**2)
    sigma = np.hypot(SIGMA, blur)
    grid = np.arange(-520.0, 520.01, 1.0)
    # The exposure midpoint sampling is uniform. Integrate the endpoint halves.
    result = np.zeros((len(CA_REST), len(grid)))
    for i, vel in enumerate(shifts):
        a = (grid[:, None, None] - ATOMS[None, :, None] - vel[None, None, :]) / sigma
        profiles = np.trapezoid(np.exp(-0.5 * a * a), axis=-1) / (len(vel) - 1)
        result += weights[:, i] @ profiles.T * (SIGMA / sigma)
    return grid, result


def compare(obs, profile, window):
    grid, shapes = profile
    parts = []
    for w, shape in zip(CA_REST, shapes, strict=True):
        speed = C * (obs.angstrom.to_numpy() / w - 1)
        good = abs(speed) < window
        parts.append((speed[good], obs.flux.to_numpy()[good], obs.err.to_numpy()[good], shape))

    def losses(delta):
        result = []
        for v, y, error, h in parts:
            x = np.column_stack([np.ones_like(v), v / window, -np.interp(v + delta, grid, h)])
            b = solve(x / error[:, None], y / error)
            if b[-1] < 0:
                b = np.r_[solve(x[:, :2] / error[:, None], y / error), 0.0]
            result.append(np.sum(((x @ b - y) / error) ** 2))
        return np.array(result)

    shifts = np.arange(-130, 131, 5)
    best = shifts[np.argmin([sum(losses(u)) for u in shifts])]
    fit = minimize_scalar(
        lambda u: sum(losses(u)), bounds=(max(-130, best - 5), min(130, best + 5)), method="bounded"
    )
    if not fit.success:
        raise ArithmeticError(fit.message)
    e = losses(fit.x)
    return dict(window=window, registration=fit.x, line1=e[0], line2=e[1], line3=e[2], total=e.sum())


def rave(folder):
    d, _ = locked(folder)
    tic = PRIMARY[0]
    rows = []
    obs = table("rave-flux", DERIVED)
    t = interval(targets().loc[tic])
    for rec in d[(d.tic == tic) & (d.excluded == -1)].itertuples():
        shifts, weights = spectral_prediction(rec, t)
        delta = shifts[0] - shifts[-1]
        for resolution, windows in [(7500, (225, 180, 270)), (6500, (225,)), (8500, (225,))]:
            profile = fluxes(shifts, weights, resolution)
            for window in windows:
                rows.append(
                    dict(
                        tic=tic,
                        mask=rec.mask,
                        model=rec.model,
                        resolution=resolution,
                        shift=np.mean(delta),
                        **compare(obs, profile, window),
                    )
                )
    return pd.DataFrame(rows)


def analyze(folder):
    w = wasp(folder)
    r = rave(folder)
    print(
        w[w.omitted < 0][
            ["sample", "model", "A", "nights", "linear_min", "wide_min", "wide_lo", "wide_hi"]
        ]
        .round(3)
        .to_string(index=False)
    )
    print(r.query("window==225 and resolution==7500").round(2).to_string(index=False))
    write_csv(w, folder / "profile-wasp.csv")
    write_csv(r, folder / "profile-rave.csv")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=RESULTS)
    analyze(parser.parse_args().out)
