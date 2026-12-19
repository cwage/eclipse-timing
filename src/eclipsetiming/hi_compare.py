"""Fixed clocks, sensitivity tests and orbit-phase randomization for the HI-1 photometry."""

import argparse
from pathlib import Path

import numpy as np
import pandas as pd

from .core import DAY, DERIVED, RESULTS, table, targets, write_csv
from .hi_batch import windows
from .hi_clock import CLOCKS, DEPTH, NPHASE, SCIENCE, STEP, TIC, prepare
from .hi_constant import params
from .hi_first import DELAYS, FIRST, load, minute, summary
from .hi_patches import STARS
from .hi_phot import MEASURE, mad
from .orbit import design

EXTRA = ("shorter", "pipeline", "calcium")
ALL = (*CLOCKS, *EXTRA)
DRAWS = 100_000
SEED = 190834


def score(a, b):
    if b <= 0:
        raise ValueError("Uninformative timing sample")
    return dict(
        depth_pct=100 * a / b,
        error_pct=100 / b**0.5,
        coefficient=a / b**0.5,
        fixed_gain=2 * DEPTH * a - DEPTH**2 * b,
        num=a,
        den=b,
    )


def corrected(c, models):
    phase = c.phases.copy()
    ref = phase["reference"]
    mat = design(c.o, ref)
    for mode in EXTRA:
        phase[mode] = ref - (mat @ models[mode]) / (DAY * c.o.inner_days)
    return phase


def stats(c, models, grid=False):
    phase = corrected(c, models)
    out = []
    sweeps = []
    ref = phase["reference"]
    for label, q in phase.items():
        trace = c.evaluate(q, STEP if (grid and label in CLOCKS) else [0])
        a, b = trace[:, 0]
        core = abs(q - np.rint(q)) < c.o.sigma_phase
        s = score(a, b)
        if grid and label in CLOCKS:
            z = trace[0] / np.sqrt(trace[1])
            s["rank"] = 1 + np.count_nonzero(z > z[0])
            s["strongest_shift_min"] = ((STEP[np.argmax(z)] + 0.5) % 1 - 0.5) * minute(c.o)
            s["peak"] = np.max(z)
            sweeps.append(trace)
        out.append(
            dict(
                clock=label,
                frames=len(q),
                cycles=len(np.unique(np.rint(q[core]))),
                core=core.sum(),
                predicted_min=np.median(ref - q) * minute(c.o),
                **s,
            )
        )
    return out, np.asarray(sweeps)


def visits(selection):
    models = params(targets().loc[TIC])
    rows = []
    timing = []
    traces = {}
    support = []
    for rec in windows(selection):
        name = rec.visit
        allstars = load(name)
        tab = table("hi-" + name + "-times", DERIVED)
        raw = allstars[allstars.star == SCIENCE]
        usable = tab.status == "ok"
        qc = dict(
            visit=name,
            role=rec.role,
            side=rec.side,
            files=len(tab),
            outside=sum(tab.status == "outside"),
            registered=len(raw),
            quality_ok=usable.sum(),
            uk_listed=raw.listed.sum(),
            with_flux=raw.flux.count(),
            measured=0,
            aperture=0,
            max_error_midpoint_s=tab.midpoint_error_s[usable].abs().max(),
            max_header_diff_s=(tab.header_delay[usable] - tab.jpl_delay[usable]).abs().max(),
            median_btjd=raw.btjd.median(),
        )
        for s in STARS[MEASURE]:
            phot = allstars[allstars.star == s]
            variants = [("flux", "main"), ("aperture", "main")]
            if s == SCIENCE:
                variants.extend([("flux", "simple"), ("flux", "stiff")])
            for key, variant in variants:
                try:
                    c = prepare(phot, key, variant)
                except ValueError as exc:
                    if not str(exc).startswith("Too few exposures"):
                        raise
                    continue
                meta = dict(
                    visit=name, side=rec.side, role=rec.role, star=s, method=key, variant=variant
                )
                if s == SCIENCE and variant == "main":
                    qc["measured" if key == "flux" else "aperture"] = len(c.data)
                do_grid = s == SCIENCE and variant == "main"
                fixed, tr = stats(c, models, do_grid)
                rows.extend([{**meta, **r} for r in fixed])
                if do_grid:
                    traces[name, key] = tr
                    profile = c.evaluate(c.phases["reference"], DELAYS / minute(c.o))
                    info = summary(c.o, name, key, DELAYS, profile)
                    shift = next(x for x in fixed if x["clock"] == "reference")
                    timing.append(
                        dict(
                            **info,
                            side=rec.side,
                            role=rec.role,
                            frames=len(c.data),
                            scatter_pct=100 * mad(c.clean * c.sigma),
                            median_btjd=c.data.btjd.median(),
                            global_peak_min=shift["strongest_shift_min"],
                            **{x["clock"] + "_min": x["predicted_min"] for x in fixed},
                        )
                    )
        support.append(qc)
        print(name, qc["measured"], "profile", qc["aperture"], "circular", flush=True)
    return pd.DataFrame(rows), pd.DataFrame(timing), pd.DataFrame(support), traces


def groups(d):
    """Keep the development visit outside both historical and later tests."""
    validation = d.role == "validation"
    yield "validation", d[validation]
    yield "validation_A", d[validation & (d.side == "a")]
    yield "validation_B", d[validation & (d.side == "b")]
    yield "later", d[d.role == "later"]
    yield "after_four", d[~d.visit.isin(FIRST)]
    yield "A11-14", d[d.visit.isin(["A11", "A12", "A13", "A14"])]
    yield "development", d[d.role == "development"]
    yield "all", d


def combine(traces, shifts):
    """One circular phase shift per visit and draw. All models in that visit move together."""
    n, models, st, nphase = traces.shape
    if shifts.shape[1] != n or st != 2 or np.min(shifts) < 0 or np.max(shifts) >= nphase:
        raise ValueError("Invalid randomization dimensions")
    total = np.zeros((len(shifts), models, 2))
    for j in range(n):
        total += np.moveaxis(traces[j], -1, 0)[shifts[:, j]]
    return total[:, :, 0] / np.sqrt(total[:, :, 1])


def null(grid, draws, seed):
    n, m, _, k = grid.shape
    rng = np.random.default_rng(seed)
    original = combine(grid, np.zeros((1, n), dtype=int))[0]
    n_above = np.zeros(m, dtype=int)
    any_above = np.zeros(m, dtype=int)
    maxima = []
    for j in range(0, draws, 5000):
        shifts = rng.integers(k, size=(min(5000, draws - j), n))
        v = combine(grid, shifts)
        maxima.append(v.max(axis=1))
        n_above += (v >= original).sum(axis=0)
        any_above += (maxima[-1][:, None] >= original).sum(axis=0)
    stack = grid.sum(axis=0)
    sweep = stack[:, 0, :] / np.sqrt(stack[:, 1, :])
    limit = np.quantile(np.concatenate(maxima), 0.99)
    return [
        dict(
            clock=label,
            draws=draws,
            exceed=n_above[i],
            any_clock=any_above[i],
            p_same=(n_above[i] + 1) / (draws + 1),
            p_six=(any_above[i] + 1) / (draws + 1),
            q99_six=limit,
            rank=1 + sum(sweep[i] > sweep[i, 0]),
            peak=sweep[i].max(),
            peak_shift_cycle=(np.argmax(sweep[i]) / k + 0.5) % 1 - 0.5,
            coefficient=original[i],
        )
        for i, label in enumerate(CLOCKS)
    ]


def aggregate(rows, traces, draws):
    total = []
    random = []
    checks = []
    for j, (sample, d) in enumerate(groups(rows)):
        if not len(d):
            continue
        for (star, method, variant), part in d.groupby(["star", "method", "variant"], sort=True):
            key = dict(
                sample=sample, star=star, method=method, variant=variant, visits=part.visit.nunique()
            )
            main = star == SCIENCE and variant == "main"
            if main and part.visit.nunique() >= 2:
                grid = np.stack([traces[v, method] for v in part.visit.unique()])
                if grid.shape[1:] != (len(CLOCKS), 2, NPHASE):
                    raise ValueError("Unexpected phase grid")
                random.extend([{**key, **v} for v in null(grid, draws, SEED + j)])
            for clock, r in part.groupby("clock"):
                a, b = r.num.sum(), r.den.sum()
                z = score(a, b)
                omit = (a - r.num.to_numpy()) / np.sqrt(np.maximum(b - r.den.to_numpy(), 1e-8))
                total.append(
                    dict(
                        **key,
                        clock=clock,
                        frames=r.frames.sum(),
                        core=r.core.sum(),
                        cycles=r.cycles.sum(),
                        positive=(r.num > 0).sum(),
                        improved=(r.fixed_gain > 0).sum(),
                        min_omission=omit.min() if len(omit) > 1 else np.nan,
                        **z,
                    )
                )
            if main:
                checks.extend(paired(part, key, SEED + 100 + j))
    return pd.DataFrame(total), pd.DataFrame(random), pd.DataFrame(checks)


def paired(d, key, seed):
    grid = d.pivot(index="visit", columns="clock", values="fixed_gain")
    if len(grid) < 2:
        return []
    rng = np.random.default_rng(seed)
    n = len(grid)
    weights = rng.multinomial(n, np.full(n, 1 / n), size=20000)
    rows = []
    for name in ("wide", "shorter", "pipeline", "calcium"):
        for other in ("linear", "reference", "bridge", "wide", "shorter"):
            if name == other:
                continue
            diff = (grid[name] - grid[other]).to_numpy()
            lo, hi = np.quantile(weights @ diff, [0.025, 0.975])
            rows.append(
                dict(
                    **key,
                    clock=name,
                    other=other,
                    better=sum(diff > 0),
                    gain=diff.sum(),
                    lo=lo,
                    hi=hi,
                    min_leave_one_out=diff.sum() - np.max(diff),
                )
            )
    return rows


def run(folder, subset=(), draws=DRAWS):
    data, timing, counts, traces = visits(subset)
    totals, ranks, contrast = aggregate(data, traces, draws)
    for name, df in [
        ("fixed", data),
        ("delays", timing),
        ("coverage", counts),
        ("aggregate", totals),
        ("null", ranks),
        ("paired", contrast),
    ]:
        write_csv(df, folder / ("hi-" + name + ".csv"))
    sel = totals[(totals.variant == "main") & (totals.method == "flux") & (totals.star == SCIENCE)]
    print(
        sel[sel["sample"] == "validation"][
            [
                "clock",
                "visits",
                "depth_pct",
                "error_pct",
                "coefficient",
                "fixed_gain",
                "positive",
                "improved",
            ]
        ]
        .round(3)
        .to_string(index=False)
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("visits", nargs="*")
    p.add_argument("--out", type=Path, default=RESULTS)
    p.add_argument("--draws", type=int, default=DRAWS)
    args = p.parse_args()
    if (args.visits or args.draws != DRAWS) and args.out.resolve() == RESULTS:
        p.error("Use a separate directory for a partial check")
    run(args.out, args.visits, args.draws)
