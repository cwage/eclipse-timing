"""Transfer complete spectral templates to dates not used to estimate them."""

import argparse
from pathlib import Path

import numpy as np
import pandas as pd

from . import disentangle as fourier
from . import lines
from .core import AU, DAY, DERIVED, PRIMARY, RESULTS, table, targets, write_csv
from .orbit import rms, solve
from .spectra import Spectra, ca_velocity, clock, search


def blocks(t):
    """Contiguous bins spanning one sixth of each RVS time baseline."""
    return np.minimum(5, ((t - t.min()) * 6 / np.ptp(t)).astype(int))


def fourier_fit(s, model, fix=None):
    tries = []
    for k1, k2, a, b in ((45, 85, 1.0, -2.0), (94, 160, -1.0, 1.5), (62, 230, 2.0, -5.0)):
        params = dict(K1=k1, K2=k2, A=a, B=b)
        start = [params[k] for k in fourier.TERMS[model]]
        tries.append(fourier.fit(s, model, start, fix=fix))
    return min(tries, key=lambda r: r[0])


def crossval(s, model, family, fix=None):
    """Train the velocities, depths, shapes and continuum on training data alone."""
    bins = blocks(s.t)
    method = lines if family == "calcium" else fourier
    fit = lines.best if family == "calcium" else fourier_fit
    pred = np.zeros_like(s.y)
    fit_rows = []
    for i in np.unique(bins):
        train, test = s.subset(bins != i), s.subset(bins == i)
        _, p = fit(train, model, fix)
        pred[:, bins == i] = method.predict(train, test, model, p)
        fit_rows.append(p)
    if family == "calcium":
        loss = np.sum(s.weight * (s.y - pred) ** 2, axis=(0, 2))
    else:
        loss = np.sum(np.abs(s.y - pred) ** 2, axis=0)
    return loss, pred, np.array(fit_rows)


def fit_report(tic, sp, phase, v0, alpha):
    by_method = [
        ("calcium", lines.prepare(sp, phase, v0)),
        ("fourier", fourier.prepare(sp, phase, v0)),
        ("fourier_low", fourier.prepare(sp, phase, v0, lo=4, hi=110)),
    ]
    summary, tests = [], []
    profiles: list[dict] = []
    for family, s in by_method:
        calcium = family == "calcium"
        models = lines.MODELS if calcium else fourier.TERMS
        fit = lines.best if calcium else fourier_fit
        cases: list[tuple[str, dict | None, str]] = [(m, None, m) for m in models]
        cases.extend([("slow", {"A": alpha}, "at_timing_scale"), ("slow", {"A": -alpha}, "reversed")])
        bins = blocks(s.t)
        for j, (model, fix, label) in enumerate(cases):
            loss, pred, folds = crossval(s, model, family, fix)
            if j == 0:
                base = loss
            gain = np.bincount(bins, weights=base - loss, minlength=6)
            _, params = fit(s, model, fix)
            col = models[model].index("A")
            summary.append(
                dict(
                    tic=tic,
                    family=family,
                    model=label,
                    n=len(s.t),
                    cv_gain_pct=100 * (1 - loss.sum() / base.sum()),
                    blocks_better=(gain > 0).sum(),
                    cv_sse=loss.sum(),
                    A_low=folds[:, col].min(),
                    A_high=folds[:, col].max(),
                    **dict(zip(models[model], params, strict=True)),
                )
            )
            for i, d in enumerate(gain):
                ix = bins == i
                tests.append(
                    dict(
                        tic=tic,
                        family=family,
                        model=label,
                        block=i,
                        n=ix.sum(),
                        baseline_sse=base[ix].sum(),
                        model_sse=loss[ix].sum(),
                        reduction=d,
                    )
                )
            if calcium and label in ("co", "slow", "static"):
                for k in range(len(s.t)):
                    for line in range(3):
                        use = s.weight[line, k] > 0
                        profiles.extend(
                            dict(
                                tic=tic,
                                model=label,
                                block=bins[k],
                                transit=sp.transit[k],
                                line=line,
                                velocity=v,
                                flux=1 - y,
                                predicted=1 - p,
                            )
                            for v, y, p in zip(
                                s.v[line, 0, use], s.y[line, k, use], pred[line, k, use], strict=True
                            )
                        )
    return summary, tests, profiles


def sensitivities(tic, sp, o, phase, vel):
    rows = []
    variants: list[tuple[str, dict]] = [
        ("standard", {}),
        ("omit850", dict(omit=0)),
        ("omit854", dict(omit=1)),
        ("omit866", dict(omit=2)),
        ("narrow", dict(window=180)),
        ("wide", dict(window=270)),
        ("equal", dict(weighted=False)),
        ("linear_phase", {}),
    ]
    for name, opts in variants:
        ph = (sp.t - o.epoch_btjd) / o.inner_days * 2 * np.pi if name == "linear_phase" else phase
        s = lines.prepare(sp, ph, vel, **opts)
        _, p = lines.best(s, "slow")
        test = crossval(s, "slow", "calcium")[0]
        base = crossval(s, "co", "calcium")[0]
        rows.append(
            dict(
                tic=tic,
                test=name,
                cv_gain_pct=100 * (1 - test.sum() / base.sum()),
                **dict(zip(lines.MODELS["slow"], p, strict=True)),
            )
        )
    return rows


def resample(tic, s, reps):
    groups = np.cumsum(np.diff(s.t, prepend=s.t[0]) > 7)
    batches = [np.flatnonzero(groups == i) for i in np.unique(groups)]
    rng = np.random.default_rng(tic)
    out = []
    for repeat in range(reps):
        index = np.concatenate([batches[i] for i in rng.integers(len(batches), size=len(batches))])
        _, p = lines.best(s.subset(index), "slow")
        boundary = any(
            min(abs(x - a), abs(x - b)) < 1.0e-4
            for x, (a, b) in zip(p, [lines.LIMITS[k] for k in lines.MODELS["slow"]], strict=True)
        )
        out.append(
            dict(
                tic=tic,
                draw=repeat,
                n_groups=len(batches),
                boundary=boundary,
                **dict(zip(lines.MODELS["slow"], p, strict=True)),
            )
        )
    return out


def single(tic, o, sp, events):
    estimates = []
    for key, v in [("archive", sp.v), ("calcium", ca_velocity(sp.flux))]:
        period, power = search(sp.t, v)
        ref = 2 * np.pi * (sp.t - o.epoch_btjd) / o.inner_days
        x = np.column_stack((np.ones(len(v)), -np.sin(ref)))
        gamma, k = solve(x, v)
        d = dict(
            tic=tic,
            source=key,
            transits=len(v),
            period_days=period,
            power=power,
            gamma=gamma,
            k=k,
            sign_matches=np.count_nonzero((v - gamma) * x[:, 1] > 0),
        )
        if tic in PRIMARY:
            phase, velocity, scale = clock(o, sp.t, events)
            x = np.column_stack([np.ones(len(v)), -np.sin(phase), np.cos(phase)])
            ext = np.column_stack([x, velocity])
            forced = v - scale * velocity
            b = solve(ext, v)
            d.update(
                A=b[3],
                timing_A=scale,
                rms_no_outer=rms(v - x @ solve(x, v)),
                rms_forced=rms(forced - x @ solve(x, forced)),
                rms_free=rms(v - ext @ b),
            )
        estimates.append(d)
    return estimates


def semiamplitude(o):
    """Photocentre velocity semi-amplitude. This is a scale, not an observed spectrum."""
    s = o.semi_major_axis / o.parallax * AU * np.sin(np.deg2rad(o.inclination))
    return (2 * np.pi * s) / (DAY * o.period * np.sqrt(1 - o.eccentricity**2))


def run(folder, reps):
    events = table("events", DERIVED)
    summary, tests, profiles, source, robust, boot = [], [], [], [], [], []
    for tic, o in targets().iterrows():
        sp = Spectra.load(tic)
        source.extend(single(tic, o, sp, events))
        if tic not in PRIMARY:
            continue
        phase, v0, alpha = clock(o, sp.t, events)
        print(tic, "K0", semiamplitude(o), "K timing", semiamplitude(o) * alpha, flush=True)
        report, folds, lines_out = fit_report(tic, sp, phase, v0, alpha)
        summary.extend(report)
        tests.extend(folds)
        profiles.extend(lines_out)
        robust.extend(sensitivities(tic, sp, o, phase, v0))
        print(
            pd.DataFrame(report).query("family=='calcium'")[["model", "cv_gain_pct", "K1", "A", "B"]],
            flush=True,
        )
        if reps:
            boot.extend(resample(tic, lines.prepare(sp, phase, v0), reps))
            sample = pd.DataFrame(boot).query("tic==@tic")
            print(
                sample[["K1", "A", "B"]].quantile([0.025, 0.5, 0.975]),
                "at bounds",
                sample.boundary.sum(),
                flush=True,
            )
    for name, rows in [
        ("velocity", source),
        ("models", summary),
        ("folds", tests),
        ("profiles", profiles),
        ("sensitivity", robust),
        ("bootstrap", boot),
    ]:
        if rows:
            write_csv(pd.DataFrame(rows), folder / f"spectral-{name}.csv")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=RESULTS)
    parser.add_argument("--reps", type=int, default=512)
    args = parser.parse_args()
    run(args.out, args.reps)
