"""Test the inferred Doppler shift against the spectra and scan data of the survey stars."""

import argparse
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.optimize import minimize_scalar

from .activity import cycle
from .astrometry import estimate, shape, visits
from .core import DERIVED, RESULTS, table, write_csv
from .fetch import gaia
from .orbit import orbit, rms, solve
from .spectra import Spectra, ca_velocity, read_rvs, search
from .spectral_tests import blocks
from .survey_data import fields
from .timing import validate

LEAD = 302133881


def fetch():
    stars = fields()
    for tic in [LEAD, *[i for i in stars.index if i != LEAD]]:
        gaia(tic, stars.loc[tic])


def prepare(folder):
    ast = []
    for tic, o in fields().iterrows():
        if tic != 289095474:
            read_rvs(o).save(tic, folder)
        ast.append(visits(o))
    write_csv(pd.concat(ast, ignore_index=True), folder / "survey-scans.csv")


def short_design(q, second=False):
    terms = [np.ones_like(q), -np.sin(q), np.cos(q)]
    if second:
        terms.extend([np.sin(2 * q), np.cos(2 * q)])
    return np.column_stack(terms)


def outer_search(t, y, inner_days, limits=(60.0, 2000.0)):
    """Fit the short signal and a single slower sinusoid together, without Gaia elements."""
    dt = t - t.mean()
    x = short_design(2 * np.pi * dt / inner_days)

    def error(f):
        q = 2 * np.pi * f * dt
        a = np.column_stack([x, np.sin(q), np.cos(q)])
        return rms(y - a @ solve(a, y))

    f = np.linspace(1 / limits[1], 1 / limits[0], 1001)
    best = int(np.argmin([error(r) for r in f]))
    fit = minimize_scalar(
        error,
        method="bounded",
        bounds=(f[max(best - 1, 0)], f[min(best + 1, len(f) - 1)]),
        options={"xatol": 1.0e-12},
    )
    opt = min((fit.fun, fit.x), (error(f[best]), f[best]))
    return 1 / opt[1], opt[0]


def check_spectra(o, sp):
    rows = []
    t = sp.t
    group = blocks(t)
    labels = np.unique(group)
    phase = 2 * np.pi * cycle(o, t)
    plain = 2 * np.pi * (t - o.epoch_btjd) / o.inner_days
    v = orbit(o, t)[1]
    data = pd.DataFrame(
        dict(
            tic=o.name,
            transit_id=sp.transit,
            btjd=t,
            group=group,
            phase=(phase / (2 * np.pi)) % 1,
            rv_kms=sp.v,
            calcium_kms=ca_velocity(sp.flux),
            predicted_wide_kms=o.scale * v,
        )
    )
    for kind, y in [("pipeline", sp.v), ("calcium", data.calcium_kms.to_numpy())]:
        short, power = search(t, y)
        period, residual = outer_search(t, y, o.inner_days)
        for label, q, harm in [
            ("timed", phase, False),
            ("harmonic", phase, True),
            ("uncorrected", plain, False),
        ]:
            x = short_design(q, harm)
            full = np.column_stack([x, v])
            free = solve(full, y)
            omit = [solve(full[group != k], y[group != k])[-1] for k in labels]
            a = validate(x, y, group)
            b = validate(x, y - o.scale * v, group)
            c = validate(full, y, group)
            if label == "timed":
                data[kind + "_inner_error_kms"] = a
                data[kind + "_timing_error_kms"] = b
                data[kind + "_wide_kms"] = y - x @ free[:-1]
            rows.append(
                dict(
                    tic=o.name,
                    spectrum=kind,
                    inner_model=label,
                    n=len(t),
                    blocks=len(labels),
                    short_search_days=short,
                    short_search_power=power,
                    outer_search_days=period,
                    outer_search_fit_kms=residual,
                    catalogue_days=o.period,
                    K_kms=np.hypot(*free[1:3]),
                    A_TARS=o.scale,
                    A_velocity=free[-1],
                    omit_min=min(omit),
                    omit_max=max(omit),
                    inner_cv_kms=rms(a),
                    timing_cv_kms=rms(b),
                    free_cv_kms=rms(c),
                    improved_blocks=sum(rms(a[group == k]) > rms(b[group == k]) for k in labels),
                )
            )
    return data, rows


def run(folder):
    scans = table("survey-scans", DERIVED)
    epochs, estimates, ast = [], [], []
    for tic, o in fields().iterrows():
        sp = Spectra.load(tic)
        detail, results = check_spectra(o, sp)
        epochs.append(detail)
        estimates.extend(results)
        d = scans[scans.tic == tic].sort_values("days")
        row = dict(
            tic=tic,
            n=len(d),
            catalogue_days=o.period,
            catalogue_mas=o.semi_major_axis,
            catalogue_inc_deg=o.inclination,
        )
        try:
            _, seed, fit = estimate(d)
            size, inc, _ = shape(fit)
            row.update(
                seed_days=seed,
                period_days=fit[0],
                ecc=fit[1],
                axis_mas=size,
                inc_deg=inc,
                parallax_mas=fit[7],
                status="fit",
            )
        except (ValueError, RuntimeError, np.linalg.LinAlgError) as exc:
            row.update(status=str(exc))
        ast.append(row)
    fits = pd.DataFrame(estimates)
    summary = pd.DataFrame(ast)
    write_csv(pd.concat(epochs, ignore_index=True), folder / "survey-spectrum-epochs.csv")
    write_csv(fits, folder / "survey-spectra.csv")
    write_csv(summary, folder / "survey-astrometry.csv")
    cols = [
        "tic",
        "spectrum",
        "outer_search_days",
        "A_velocity",
        "omit_min",
        "omit_max",
        "inner_cv_kms",
        "timing_cv_kms",
        "improved_blocks",
    ]
    print(fits[fits.inner_model == "timed"][cols].round(3).to_string(index=False))
    print(
        summary[["tic", "catalogue_days", "period_days", "axis_mas", "status"]]
        .round(3)
        .to_string(index=False)
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--fetch", action="store_true")
    p.add_argument("--prepare", action="store_true")
    p.add_argument("--out", type=Path)
    args = p.parse_args()
    if args.fetch:
        fetch()
    if args.prepare:
        prepare(args.out or DERIVED)
    if not args.prepare and not args.fetch:
        run(args.out or RESULTS)
