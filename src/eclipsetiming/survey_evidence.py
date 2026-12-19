"""Check other telescopes against the same survey candidates at the predicted phases."""

import argparse
from pathlib import Path

import numpy as np
import pandas as pd

from .activity import cycle
from .cohort_pixels import forecasts
from .core import DERIVED, RESULTS, table, write_csv
from .orbit import orbit, rms, solve
from .spectral_tests import blocks
from .survey_data import match_series
from .timing import validate


def velocity(o, rv):
    d = rv[rv.source_id == o.source_id]
    t = d.btjd.to_numpy()
    y = d.radial_velocity.to_numpy()
    phase = cycle(o, t) * 2 * np.pi
    v = orbit(o, t)[1]
    grp = blocks(t)
    x = np.column_stack([np.ones_like(t), np.sin(phase), np.cos(phase)])
    full = np.column_stack([x, v])
    coeff = solve(full, y)
    free = validate(full, y, grp)
    init = validate(x, y, grp)
    forced = validate(x, y - o.scale * v, grp)
    rows = [
        dict(
            tic=o.name,
            btjd=t0,
            v_kms=k,
            phase=q % 1,
            group=g,
            inner_error_kms=a,
            free_error_kms=b,
            timing_error_kms=c,
        )
        for t0, k, q, g, a, b, c in zip(t, y, phase / (2 * np.pi), grp, init, free, forced, strict=True)
    ]
    report = dict(
        tic=o.name,
        visits=len(t),
        date_blocks=len(np.unique(grp)),
        gamma_kms=coeff[0],
        K_kms=np.hypot(*coeff[1:3]),
        A_velocity=coeff[-1],
        A_TARS=o.scale,
        inner_rms_kms=rms(init),
        free_rms_kms=rms(free),
        timing_rms_kms=rms(forced),
    )
    return rows, report


def corr(d):
    if len(d) < 3:
        return np.nan
    return d.g_pct.corr(d.tess_pct)


def run(folder):
    g = table("survey-gaia", DERIVED)
    rv = table("cohort-rvs", DERIVED)
    shared, summary, vel, individual = [], [], [], []
    for prefix in ["cohort", "extra"]:
        visits = table(prefix + "-visits", DERIVED)
        with np.load(DERIVED / (prefix + "-pixels.npz"), allow_pickle=False) as z:
            for tic, o in forecasts(prefix).iterrows():
                errors, report = velocity(o, rv)
                vel.append(report)
                individual.extend(errors)
                data = g[g.tic == tic].copy()
                data["g_pct"] = 100 * (data.g_flux / data.g_flux.median() - 1)
                q = cycle(o, data.btjd.to_numpy())
                data["outside"] = abs(q - 0.5 * np.rint(2 * q)) > 4 * o.sigma_phase
                matched = match_series(data, z, tic, visits)
                if matched is None:
                    summary.append(dict(tic=tic, g_points=len(data), n=0, outside_n=0))
                    continue
                matched["cluster"] = np.floor(matched.btjd).astype(int)
                shared.append(matched)
                outside = matched[matched.outside]
                out = dict(
                    tic=tic,
                    g_points=len(data),
                    n=len(matched),
                    outside_n=len(outside),
                    distinct_times=matched.btjd.nunique(),
                    clusters=matched.cluster.nunique(),
                    correlation=corr(matched),
                    outside_corr=corr(outside),
                )
                if len(outside) > 4:
                    omit = [corr(outside[outside.cluster != j]) for j in outside.cluster.unique()]
                    out.update(outside_low=np.nanmin(omit), outside_high=np.nanmax(omit))
                summary.append(out)
    v = pd.DataFrame(vel)
    print(v.round(3).to_string(index=False))
    write_csv(pd.DataFrame(summary), folder / "survey-overlap.csv")
    write_csv(pd.concat(shared, ignore_index=True), folder / "survey-pairs.csv")
    write_csv(v, folder / "survey-velocity.csv")
    write_csv(pd.DataFrame(individual), folder / "survey-velocity-epochs.csv")
    ir = table("infrared-visits", RESULTS).query("time_scale == 'UTC'")
    cases = []
    ir["suspect"] = (ir.FlRV & (1 << 11)) != 0
    for (model, flag), d in ir.groupby(["model", "suspect"]):
        cases.append(
            dict(
                model=model,
                rv_suspect=flag,
                n=len(d),
                rms_kms=rms(d.error_kms),
                suspect_rotation=((d.SFlag & (1 << 23)) != 0).sum(),
                median_abs_kms=np.median(abs(d.error_kms)),
            )
        )
    write_csv(pd.DataFrame(cases), folder / "infrared-flags.csv")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out", type=Path, default=RESULTS)
    run(p.parse_args().out)
