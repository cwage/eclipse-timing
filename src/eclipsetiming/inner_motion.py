"""Test for motion at the eclipse period using the individual Gaia position transits."""

import argparse
from dataclasses import dataclass
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.optimize import least_squares

from .astrometry import basis, trajectory
from .core import DERIVED, PRIMARY, RESULTS, table, targets, write_csv
from .ground import predict_phases
from .inner_scale import models
from .orbit import rms, solve
from .spectral_tests import blocks


@dataclass
class Scans:
    measured: pd.DataFrame
    t: np.ndarray
    h: np.ndarray
    y: np.ndarray
    initial: np.ndarray
    turns: np.ndarray
    labels: np.ndarray

    @classmethod
    def sample(cls, o, data, events, cut):
        all_rows = data.loc[data.tic == o.name].sort_values("btjd")
        phases = predict_phases(o, all_rows.btjd.to_numpy(), events)[1]
        distance = np.abs(phases - 0.5 * np.rint(2 * phases))
        good = distance > cut * o.sigma_phase if cut else np.ones(len(phases), bool)
        d = all_rows[good].copy()
        seed = np.array([o.period, o.eccentricity, -2 * np.pi * o.t_periastron / o.period])
        t = d.days.to_numpy()
        return cls(d, t, basis(d), d.al_mas.to_numpy() * 1000, seed, phases[good], blocks(t))

    def wide(self, p=None):
        return trajectory(self.h, self.t, self.initial if p is None else p)

    def short(self, quarter=0, offset=0):
        # The time of minimum light sets the conjunction, with unknown sky direction.
        shift = offset * (self.t - (self.t.min() + self.t.max()) / 2) / np.ptp(self.t)
        wave = np.sin(2 * np.pi * (self.turns + 0.25 * quarter + shift))
        return self.h[:, :2] * wave[:, None]


def operator(x, labels):
    """Apply a fixed-design held-out regression to one series or many simulated series."""
    if len(labels) != len(x) or len(np.unique(labels)) < 2:
        raise ValueError("Invalid holdout groups")
    z = np.eye(len(x))
    for label in np.unique(labels):
        test = labels == label
        train = ~test
        if np.linalg.matrix_rank(x[train]) != x.shape[1]:
            raise ValueError("Rank-deficient training fold")
        z[np.ix_(test, train)] = -x[test] @ np.linalg.pinv(x[train])
    return z


def nested(x, short, y, labels):
    u = np.column_stack([x, short])
    base = operator(x, labels) @ y
    alt = operator(u, labels) @ y
    return base, alt, solve(u, y)[-2:]


def free_orbit(d, short):
    """Re-estimate all long elements near the catalogue orbit using training transits."""
    p0 = d.initial
    bounds = (
        [0.7 * p0[0], 0, p0[2] - np.pi],
        [1.3 * p0[0], 0.9, p0[2] + np.pi],
    )
    y = d.y
    err = np.zeros_like(y)
    rows = []
    for k in [-1, *np.unique(d.labels)]:
        train = d.labels != k

        def fit(p, train=train):
            x = np.column_stack([d.wide(p), short])
            coef = solve(x[train], y[train])
            return y - x @ coef, coef

        def loss(p, train=train, fit=fit):
            return fit(p)[0][train]

        r = least_squares(loss, p0, bounds=bounds, x_scale="jac")
        if not r.success:
            raise RuntimeError(r.message)
        e, b = fit(r.x)
        err[~train] = e[~train]
        rows.append(
            dict(
                excluded=k,
                period=r.x[0],
                eccentricity=r.x[1],
                phase=r.x[2],
                on_boundary=bool(r.active_mask.any()),
                east_uas=b[-2] if short.shape[1] else np.nan,
                north_uas=b[-1] if short.shape[1] else np.nan,
            )
        )
    return err, pd.DataFrame(rows)


def gain(a, b):
    return 100 * (1 - np.sum(b**2, axis=0) / np.sum(a**2, axis=0))


def metrics(base, fit, label, sky):
    return dict(
        scans=len(label),
        blocks=len(np.unique(label)),
        better=int((np.bincount(label, weights=base**2 - fit**2) > 0).sum()),
        base_uas=rms(base),
        model_uas=rms(fit),
        gain_pct=gain(base, fit),
        east_uas=sky[0],
        north_uas=sky[1],
        amplitude_uas=np.linalg.norm(sky),
    )


def simulations(d, ref, key, trials=4096):
    """Wild resampling by observing group with a common random sign within each group."""
    x = d.wide()
    z = d.short()
    u = np.column_stack([x, z])
    a, b = operator(x, d.labels), operator(u, d.labels)
    inv = np.linalg.pinv(u)[-2:]
    ref_gain = gain(a @ d.y, b @ d.y)
    observed = np.linalg.norm(inv @ d.y)
    y0 = x @ solve(x, d.y)
    leverage = np.sum(x * np.linalg.pinv(x).T, axis=1)
    residual = (d.y - y0) / np.sqrt(1 - leverage)
    groups = np.cumsum(np.diff(d.t, prepend=d.t[0]) > 1.0)
    rng = np.random.default_rng(key)
    sign = rng.choice([-1.0, 1.0], size=(groups.max() + 1, trials))
    noise = residual[:, None] * sign[groups]
    angle = rng.uniform(-np.pi, np.pi, trials)
    direction = np.array([np.cos(angle), np.sin(angle)])
    template = z @ direction
    # Both operators remove any linear combination of the wide columns.
    null = gain(a @ noise, b @ noise)
    threshold = np.quantile(null, 0.95)
    for name, size in (
        ("zero", 0.0),
        ("plus", ref.dark_plus_uas),
        ("minus", ref.dark_minus_uas),
        ("10", 10),
        ("20", 20),
        ("40", 40),
        ("80", 80),
    ):
        values = noise + size * template
        estimate = inv @ values
        fitted = np.linalg.norm(estimate, axis=0)
        stat = gain(a @ values, b @ values)
        yield dict(
            case=name,
            injected_uas=size,
            groups=groups.max() + 1,
            trials=trials,
            threshold_pct=threshold,
            recovered_above_threshold=np.mean(stat > threshold),
            at_least_observed_gain=np.mean(stat >= ref_gain),
            at_least_observed_amplitude=np.mean(fitted >= observed),
            fitted_05=np.quantile(fitted, 0.05),
            fitted_50=np.median(fitted),
            fitted_95=np.quantile(fitted, 0.95),
            median_gain_pct=np.median(stat),
        )


def test_target(tic, o, data, events, ref):
    results, details, nulls, refits = [], [], [], []
    for cut in (2, 0, 1, 3):
        d = Scans.sample(o, data, events, cut)
        for name, phase in [("sine", 0), ("cosine", 1)]:
            a, b, sky = nested(d.wide(), d.short(phase), d.y, d.labels)
            results.append(
                dict(tic=tic, cut=cut, wave=name, wide="fixed", **metrics(a, b, d.labels, sky))
            )
            if cut != 2 or phase:
                continue
            info = d.measured[["tic", "transit_id", "btjd", "angle_rad"]].assign(
                eclipse_phase=d.turns % 1,
                group=d.labels,
                east=d.short()[:, 0],
                north=d.short()[:, 1],
                base_uas=a,
                model_uas=b,
            )
            details.append(info)
            for off in np.r_[-np.arange(2, 202), np.arange(2, 202)]:
                u = np.column_stack([d.wide(), d.short(offset=off)])
                e = operator(u, d.labels) @ d.y
                nulls.append(
                    dict(tic=tic, offset_bins=off, offset_cpd=off / np.ptp(d.t), gain_pct=gain(a, e))
                )
        c, m = free_orbit(d, np.empty((len(d.y), 0)))
        f, q = free_orbit(d, d.short())
        refits += [m.assign(tic=tic, cut=cut, wave="none"), q.assign(tic=tic, cut=cut, wave="sine")]
        xy = q[["east_uas", "north_uas"]].iloc[0].to_numpy()
        results.append(dict(tic=tic, cut=cut, wave="sine", wide="refit", **metrics(c, f, d.labels, xy)))
        if cut == 2:
            details[0]["refit_base_uas"] = c
            details[0]["refit_model_uas"] = f
    original = Scans.sample(o, data, events, 2)
    simulations_table = pd.DataFrame(simulations(original, ref, tic)).assign(tic=tic)
    return {
        "motion": pd.DataFrame(results),
        "scans": pd.concat(details),
        "refits": pd.concat(refits),
        "frequencies": pd.DataFrame(nulls),
        "injections": simulations_table,
    }


def run(folder):
    scans = table("astrometry", DERIVED)
    phot = table("scan-flux", DERIVED)
    data = scans.merge(phot, on=["tic", "transit_id"], validate="one_to_one")
    events = table("events", DERIVED)
    estimates = models()
    main = estimates[(estimates.selection == "all") & (estimates.omitted == -1)].set_index("tic")
    outputs = [test_target(tic, targets().loc[tic], data, events, main.loc[tic]) for tic in PRIMARY]
    for name in outputs[0]:
        frame = pd.concat([z[name] for z in outputs], ignore_index=True)
        if name in ("motion", "injections"):
            print(frame.round(3).to_string(index=False))
        write_csv(frame, folder / f"inner-{name}.csv")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=RESULTS)
    run(parser.parse_args().out)
