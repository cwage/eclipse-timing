"""Check disjoint eclipse samples, derivative signs and held-group predictions."""

import numpy as np
import pytest

from eclipsetiming.core import DAY, RESULTS, table, targets
from eclipsetiming.hi_drift import Curve, design, estimate, frequency, pair
from eclipsetiming.hi_fetch import TIC
from eclipsetiming.hi_k2 import read
from eclipsetiming.hi_wave import association, harmonics, robust, sample_flanks
from eclipsetiming.hi_wave_dates import covar, forecast, split
from eclipsetiming.hi_wave_pairs import pairs
from eclipsetiming.hi_wave_validation import training
from eclipsetiming.tess import windows


def main_events():
    d = table("hi-wave-measurements", RESULTS)
    return (
        d.query("method=='sap' and harmonics==3 and phase==0")
        .sort_values("cycle")
        .reset_index(drop=True)
    )


@pytest.mark.usefixtures("replay_data")
def test_flanks_and_independent_derivative():
    d = main_events()
    o = targets().loc[TIC]
    data = read()
    t = data["t"]
    y = data["flux"] / np.median(data["flux"]) - 1
    q = (t - o.epoch_btjd) / o.inner_days
    tested = 0
    for n, idx, _ in windows(o, t):
        if n not in d.cycle.to_numpy():
            continue
        side = sample_flanks(q - n, q)
        rec = d.loc[d.cycle == n].iloc[0]
        assert side is not None and not side[idx].any()
        assert np.min(np.abs(q[side] - n)) >= 0.11
        assert side.sum() == rec.flanks
        assert np.max(abs(q[idx] - n)) <= 0.10
        b = robust(harmonics(q[side] - n, 3), y[side])
        grid = (rec.predicted_s + np.array([-1.0, 1.0])) / (o.inner_days * DAY)
        v = 100 * harmonics(grid, 3) @ b
        assert (v[1] - v[0]) * 1800 == pytest.approx(rec.slope_pct_hour, abs=2e-8)
        tested += 1
    assert tested == len(d) == 56
    assert -0.81 < association(d.slope_pct_hour, d.error_s) < -0.80
    assert np.std(d.error_s) > 3 * np.std(d.smooth_bias_s)


def test_held_group_does_not_use_its_own_times():
    d = main_events()
    first = split(d, 6, 2, 7.0, 0.5)
    take = first.group.to_numpy() == 2
    mask = training(d.cycle.to_numpy(), take, 2)
    d.loc[~mask, "error_s"] += 5555
    second = split(d, 6, 2, 7.0, 0.5)
    for key in ("smooth", "smooth_slope", "local", "local_slope"):
        assert np.array_equal(first.loc[take, key], second.loc[take, key])
    assert np.all(first.closest > 2)
    assert not np.allclose(first.smooth, second.smooth)
    assert all(first.group.diff().dropna() >= 0)


def test_smooth_predictor_solves_joint_normal_equations():
    d = main_events()
    n = d.cycle.to_numpy()
    test = np.arange(12, 22)
    keep = training(n, test, 2)
    y = d.error_s.to_numpy()
    slope = d.slope_pct_hour.to_numpy()
    c = covar(n, 7)
    h = np.column_stack([np.ones(len(n)), slope])
    k = c[keep][:, keep] + 0.25 * np.eye(sum(keep))
    full = np.block([[k, h[keep]], [h[keep].T, np.zeros((2, 2))]])
    rhs = np.vstack([c[keep][:, test], h[test].T])
    weights = np.linalg.solve(full, rhs)[:-2]
    assert np.allclose(weights.T @ h[keep], h[test])
    predicted = forecast(n, slope, y, keep, test, 7, 0.5)
    assert np.allclose(weights.T @ y[keep], predicted["smooth_slope"], atol=1e-7)
    assert np.allclose(predicted["local"], np.interp(n[test], n[keep], y[keep]))


def test_held_photometry_and_failure_modes():
    rows = table("hi-wave-held", RESULTS).query(
        "method=='sap' and sample=='all' and scale==7 and ratio==0.5 and folds==6 and gap==2"
    )
    report = table("hi-wave-dates", RESULTS).query(
        "method=='sap' and sample=='all' and scale==7 and ratio==0.5 and folds==6 and gap==2 and subset=='all'"
    )
    assert set(rows.group) == set(range(6)) and rows.exposures.sum() == 661
    for r in report.itertuples():
        for tag, name in [("before", r.predictor), ("after", r.predictor + "_slope")]:
            err = rows.observed_s - rows[name]
            assert np.sqrt(np.mean(err**2)) == pytest.approx(getattr(r, tag + "_s"))
            f = rows[name + "_sse"].sum() / rows.exposures.sum()
            assert 1e6 * np.sqrt(f) == pytest.approx(getattr(r, tag + "_ppm"))
    assert report[report.predictor == "smooth"].after_s.item() < 86
    assert report[report.predictor == "local"].after_s.item() > 104
    assert np.sum(rows.extrapolate) == 15


def test_shallow_pairing_does_not_fill_gaps():
    d = table("hi-wave-measurements", RESULTS).query(
        "method=='sap' and harmonics==3 and not control and not boundary and depth_pct>0"
    )
    q = pairs(d)
    assert len(q) == 48
    ref = d.set_index("cycle")
    prev = ref.loc[q.cycle - 0.5].error_s.to_numpy()
    later = ref.loc[q.cycle + 0.5].error_s.to_numpy()
    assert np.allclose((prev + later) / 2, q.error_s_mean)
    assert abs(association(q.error_s, q.error_s_mean)) < 0.15
    assert np.all(np.isin(q.cycle, d.cycle))


@pytest.mark.parametrize("offset", [-0.055, 0.0, 0.0057])
def test_frequency_and_conditioning(offset):
    q = np.arange(0, 59, 0.018)
    q = q[abs(q - 0.5 * np.rint(2 * q)) > 0.065]
    wave = pair(q * (1 + offset)) @ np.array([1.2, 1.6])
    signal = wave + 1 - 0.07 * q + pair(2 * q) @ np.array([0.5, -0.2])
    c = Curve(q, signal, q.min(), np.ptp(q))
    best, _ = frequency(c)
    _, check = estimate(c, best)
    assert best == pytest.approx(offset, abs=1e-8)
    assert check["amplitude_pct"] == pytest.approx(2.0, abs=1e-6)
    assert check["rms_pct"] < 1e-5
    assert np.allclose(design(c, 0.0, True), design(c, 1e-8, True), atol=1e-6)
    assert np.linalg.matrix_rank(design(c, 0.0, True)) == 10


def test_dual_frequency_and_amplitudes():
    q = np.linspace(-230, -180, 1901)
    fixed = pair(q) @ np.array([3.0, -4.0])
    alternate = pair(q * 1.0115) @ np.array([-1.6, 1.2])
    c = Curve(q, fixed + alternate, q.min(), np.ptp(q))
    best, _ = frequency(c, True)
    _, model = estimate(c, best, True)
    assert best == pytest.approx(0.0115, abs=1e-8)
    assert model["amplitude_pct"] == pytest.approx(2.0, abs=1e-6)
    assert model["orbital_amp_pct"] == pytest.approx(5.0, abs=1e-6)


def test_drift_does_not_transfer():
    a = table("hi-drift-fits", RESULTS).query("series=='base'")
    base = a[(a.section == "full") & a.method.str.startswith("S")].pivot(
        index="method", columns="model", values="rms_pct"
    )
    assert len(base) == 3 and (base.k2 > base.locked).all()
    half = a.query("method=='sap' and section in ('first','second') and model=='free'")
    assert np.prod(half.minutes_from_orbit) < 0
    assert np.all(half.held_pct > half.held_0_pct)
    checks = table("hi-drift-injection", RESULTS)
    assert np.max(abs(checks.error_min)) < 1.8
