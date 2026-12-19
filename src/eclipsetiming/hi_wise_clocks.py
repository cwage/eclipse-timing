"""Can the externally fixed schedules tell apart sparse infrared measurements?"""

import argparse
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.optimize import nnls

from .core import DAY, DERIVED, RESULTS, table, targets, write_csv
from .hi_wise_test import BANDS, SEED, choices, fit, project, remove, sample
from .timing import trapezoid

MODES = (
    "standard",
    "strict",
    "unsaturated",
    "relaxed",
    "trend",
    "narrow",
    "broad",
    "primary",
)


def visits(d, mode):
    if mode == "strict":
        h = sample(d, "standard")
        centre = h.groupby(["visit", "band"]).magnitude.transform("median")
        h["clean"] = (
            (h.fit_chi < 3)
            & (h.mag_error < 0.05)
            & (h.nb == 1)
            & ((h.survey == "AllWISE") | h.saturation.eq(0))
            & (abs(h.magnitude - centre) < 0.08)
        )
        return sample(h, "clean")
    return sample(d, mode if mode in ("relaxed", "unsaturated") else "standard")


def project_visit(t, group, w, values, trend):
    """Remove only the visit zero or line from each column in weighted coordinates."""
    z = np.empty_like(values, dtype=float)
    for visit in np.unique(group):
        i = group == visit
        x = w[i, None]
        if trend and np.ptp(t[i]) > 0.05:
            x = np.column_stack((w[i], w[i] * (t[i] - np.mean(t[i]))))
        z[i] = remove(w[i, None] * values[i], project(x))
    return z


def solution(x, missing):
    """Harmonics unconstrained, eclipse amplitudes nonnegative."""
    harmonic = x[:, :4]
    base = project(harmonic)
    depth = nnls(remove(x[:, 4:], base), remove(missing, base))[0]
    beta = np.linalg.lstsq(harmonic, missing - x[:, 4:] @ depth, rcond=1e-10)[0]
    return np.r_[beta, depth]


def template(clock, q, scale, centre=0.0):
    d = q - centre
    # Keep the exposure duration fixed for the trapezoid.
    if clock.sigma > 0:
        return np.exp(-0.5 * ((d - np.rint(d)) / (clock.sigma * scale)) ** 2)
    return trapezoid(d - np.rint(d), clock.flat * scale, clock.edge * scale, 8 / (DAY * clock.period))


def holdout(o, d, mode, clocks, preferred):
    """Project out each visit’s unknown zero point and predict its dips from other visits."""
    t = d.btjd.to_numpy()
    group = d.visit.to_numpy()
    w = 1 / (0.4 * np.log(10) * d.mag_error.to_numpy())
    y = 1 - 10 ** (-0.4 * (d.magnitude.to_numpy() - d.magnitude.median()))
    phases = {k: c.phase(o, t) for k, c in clocks.items()}
    phi = phases[preferred] * 2 * np.pi
    basis = np.column_stack([np.sin(phi), np.cos(phi), np.sin(2 * phi), np.cos(2 * phi)])
    scale = {"narrow": 0.8, "broad": 1.2}.get(mode, 1.0)
    rows = []
    points = []
    for key, clock in clocks.items():
        primary = template(clock, phases[key], scale)
        half = preferred if mode == "primary" else key
        shallow = template(clocks[half], phases[half], scale, 0.5)
        x = np.column_stack((basis, primary, shallow))
        z = project_visit(t, group, w, np.column_stack((x, y)), mode == "trend")
        for j in np.unique(group):
            test = group == j
            beta = solution(z[~test, :-1], z[~test, -1])
            residual = z[test, -1] - z[test, :-1] @ beta
            v = d[test]
            if v.survey.nunique() != 1:
                raise ValueError("Visit crosses WISE missions")
            rows.append(
                dict(
                    visit=j,
                    clock=key,
                    primary_pct=100 * beta[-2],
                    shallow_pct=100 * beta[-1],
                    btjd=t[test].mean(),
                    n=test.sum(),
                    survey=v.survey.iloc[0],
                    core=sum(primary[test] >= 0.5),
                    loss=residual @ residual,
                    ss_pct=np.sum((100 * residual / w[test]) ** 2),
                )
            )
            if mode == "standard" and key == preferred:
                dt = (phases[key][test] - np.rint(phases[key][test])) * clock.period * 1440
                # Remove harmonic, secondary and local nuisance. Add back the held primary.
                model = primary[test] * beta[-2]
                points.append(
                    pd.DataFrame(
                        dict(
                            visit=j,
                            exposure=v.exposure,
                            btjd=t[test],
                            minutes=dt,
                            magnitude=v.magnitude,
                            baseline_removed_pct=-100 * (residual / w[test] + model),
                            model_pct=-100 * model,
                            core=primary[test] >= 0.5,
                            width_sigma=100 / w[test],
                            survey=v.survey,
                        )
                    )
                )
    return pd.DataFrame(rows), points


def summarize(d, key):
    info = []
    for band, g in [("pair", d), *d.groupby("band")]:
        if band == "pair" and g.band.nunique() < 2:
            continue
        grid = g.pivot_table(index=["survey", "visit"], columns="clock", values="loss", aggfunc="sum")
        if grid.isna().any().any():
            raise ValueError("Methods dropped different visits")
        old = grid.index.get_level_values("survey") == "AllWISE"
        n = len(grid)
        rng = np.random.default_rng(SEED + key["tic"])
        counts = rng.multinomial(n, np.full(n, 1 / n), size=20000)
        for name in grid:
            if name == key["chosen"]:
                continue
            gain = (grid[name] - grid[key["chosen"]]).to_numpy()
            lo, hi = np.quantile(counts @ gain, [0.025, 0.975])
            info.append(
                dict(
                    **key,
                    band=band,
                    alternative=name,
                    visits=n,
                    measurements=g[g.clock == name].n.sum(),
                    better=sum(gain > 0),
                    gain=gain.sum(),
                    alternative_loss=grid[name].sum(),
                    chosen_loss=grid[key["chosen"]].sum(),
                    reduction_pct=100 * gain.sum() / grid[name].sum(),
                    n_old=old.sum(),
                    early_gain=gain[old].sum(),
                    later_gain=gain[~old].sum(),
                    min_omit=gain.sum() - gain.max(),
                    max_omit=gain.sum() - gain.min(),
                    bootstrap_low=lo,
                    bootstrap_high=hi,
                )
            )
    return pd.DataFrame(info)


def run(folder):
    data = table("hi-wise", DERIVED)
    held = []
    scores = []
    strict = []
    points: list[pd.DataFrame] = []
    for tic, o in targets().iterrows():
        preferred, clocks = choices(o)
        for mode in MODES:
            source = visits(data[data.tic == tic], mode)
            groups = []
            for band in BANDS:
                d = source[source.band == band]
                if len(d) < 25 or d.visit.nunique() < 4:
                    continue
                if mode == "strict":
                    clock = clocks[preferred]
                    phase = clock.phase(o, d.btjd.to_numpy())
                    values, _, _ = fit(d, clock, phase, phase, False)
                    strict.append(dict(tic=tic, band=band, clock=preferred, **values))
                df, p = holdout(o, d, mode, clocks, preferred)
                groups.append(df.assign(band=band))
                points.extend(f.assign(tic=tic, band=band) for f in p)
            if not groups:
                continue
            key = dict(tic=tic, selection=mode, chosen=preferred)
            g = pd.concat(groups, ignore_index=True)
            held.append(g.assign(**key))
            scores.append(summarize(g, key))
    combined = pd.concat(scores, ignore_index=True)
    for name, frame in [
        ("scores", combined),
        ("strict", pd.DataFrame(strict)),
        ("held", pd.concat(held, ignore_index=True)),
        ("points", pd.concat(points, ignore_index=True)),
    ]:
        write_csv(frame, folder / ("hi-wise-" + name + ".csv"))
    print(combined.query("band=='pair' and selection=='standard'").round(2).to_string(index=False))


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out", type=Path, default=RESULTS)
    run(p.parse_args().out)
