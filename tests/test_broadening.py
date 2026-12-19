"""Numerical diagnostics for mixtures, phase handling and withheld spectra."""

import numpy as np
import pytest
from numpy.testing import assert_allclose

from eclipsetiming.core import DERIVED, PRIMARY, RESULTS, C, table
from eclipsetiming.gaia_profiles import inputs, objective, signed_phase, velocities
from eclipsetiming.line_power import coefficients, gaussian, negative_power
from eclipsetiming.line_templates import prepare
from eclipsetiming.line_width import best_ratio, pairing
from eclipsetiming.profile_timing import locked
from eclipsetiming.spectra import CA, WAVE, Spectra


def artificial(shifts):
    y = np.ones((len(shifts), len(WAVE)))
    for line, h in zip(CA, [0.15, 0.4, 0.28], strict=True):
        v = C * (WAVE / line - 1)
        y -= h * np.exp(-0.5 * ((v[None, :] - shifts[:, None]) / 42.0) ** 2)
    return y


def test_translation_preserves_power():
    v = np.array([-70.0, -12.0, 3.0, 80.0])
    y = artificial(v)
    z = negative_power(coefficients(y, 300, 1))
    assert_allclose(z, z[0], rtol=1.0e-5)
    assert_allclose(negative_power(coefficients(y + 0.05, 300, 1)), z, atol=1e-8)
    assert negative_power(coefficients((y[:1] + y[-1:]) / 2, 300, 1))[0] > z[0]
    center, width = gaussian(y, 300)
    assert_allclose(center, v, atol=1.0e-5)
    assert_allclose(width, 42.0, atol=1.0e-5)


@pytest.mark.usefixtures("replay_data")
def test_one_missing_line():
    sp = Spectra.load(PRIMARY[0])
    first = abs(C * (WAVE / CA[0] - 1)) < 315
    sp.flux[0, first] = np.nan
    s = prepare(sp, np.zeros(len(sp.t)), sp.v)
    assert not s.weight[0, 0].any()
    assert s.weight[1:, 0].all() or (s.weight[1:, 0] > 0).sum() > 120
    assert np.isfinite(s.residualize(s.data[..., None])).all()
    assert np.allclose(s.residualize(s.continuum) * s.weight[..., None], 0, atol=1.0e-12)


@pytest.mark.parametrize("r", [0.13, -0.037])
def test_sign_is_free(r):
    rng = np.random.default_rng(251101)
    u = rng.uniform(-1, 1, 200)
    v = rng.uniform(-7, 8, 200)
    y = 700 + 23 * (u + r * v) ** 2
    assert best_ratio(y, u, v) == pytest.approx(r, abs=1.0e-7)
    match = list(pairing(u, v, r))
    assert len(match) > 5
    assert len({x for pair in match for x in pair}) == 2 * len(match)
    for i, j in match:
        assert y[i] > y[j]
        assert abs(u[i] - r * v[i]) < abs(u[j] - r * v[j])


@pytest.mark.parametrize("model", ["one", "outer", "no_delay"])
@pytest.mark.usefixtures("replay_data")
def test_velocity_gradient_and_template_projection(model):
    d = inputs(PRIMARY[1], False)
    p = np.array([55.0, 1.6] + ([] if model == "one" else [-2.0]) + [signed_phase(d), -0.02])
    h = 1.0e-6
    step = h * np.eye(len(p))
    g = np.array(
        [(objective(d, model, p + z)[0] - objective(d, model, p - z)[0]) / (2 * h) for z in step]
    )
    assert_allclose(g, objective(d, model, p)[1], rtol=1e-5, atol=1.0e-6)
    jac = np.stack(
        [
            (velocities(d, model, p + z)[:, :, 0] - velocities(d, model, p - z)[:, :, 0]) / (2 * h)
            for z in step
        ],
        axis=-1,
    )
    assert_allclose(jac, velocities(d, model, p)[:, :, 1:], rtol=5e-5, atol=5e-5)


def test_saved_transits_and_masks():
    clocks, speeds = locked(RESULTS)
    param = table("gaia-width", DERIVED)
    assert len(param) == 68 and param.valid.sum() == 57
    assert sorted(param.loc[~param.valid, "invalid_reason"].unique()) == [16]
    for tic in PRIMARY:
        d = param[param.tic == tic]
        ids = speeds[
            (speeds.tic == tic) & (speeds.model == "outer") & (speeds["mask"] == "valid")
        ].transit_id
        assert np.array_equal(d.transit_id[d.valid], ids)
        for row in clocks[(clocks.tic == tic) & (clocks.excluded >= 0)].itertuples():
            g = speeds[(speeds.tic == tic) & (speeds.model == row.model) & (speeds["mask"] == row.mask)]
            assert sum(g.group != row.excluded) == row.n
    pairs = table("line-width-pairs", RESULTS)
    assert set(pairs.wide_id) | set(pairs.narrow_id) <= set(param.transit_id)


@pytest.mark.parametrize("third", [False, True])
@pytest.mark.usefixtures("replay_data")
def test_orbital_shifts_two_members(third):
    from eclipsetiming.component_check import derivatives
    from eclipsetiming.component_check import objective as inner_objective

    d = inputs(PRIMARY[0], False)
    p = np.array([71.0, -2.4, 130.0] + ([3.75] if third else []) + [signed_phase(d), 0.02])
    m = derivatives(d, p, third)
    h = 1e-6
    step = h * np.eye(len(p))
    u = m[0, :, 1]
    assert_allclose(m[1, :, 0], -p[2] * u + p[1] * d.sample.v)
    g = np.array(
        [
            (inner_objective(d, p + z, third)[0] - inner_objective(d, p - z, third)[0]) / (2 * h)
            for z in step
        ]
    )
    assert_allclose(g, inner_objective(d, p, third)[1], rtol=1.0e-5, atol=1e-6)


def test_spectral_prediction_keeps_original_short_clock():
    from eclipsetiming.profile_predictions import compare
    from eclipsetiming.score import frozen, spectral_forecast

    a = frozen()
    b = spectral_forecast()
    assert a[["tic", "cycle", "btjd_constant", "btjd_orbit"]].equals(
        b[["tic", "cycle", "btjd_constant", "btjd_orbit"]]
    )
    q = b[(b.tic == PRIMARY[1]) & (b.planned_sector == 124)]
    assert q.one_shift_s.max() < 0 < q.outer_shift_s.min()
    obs = q[["tic", "cycle"]].assign(btjd=q.btjd_outer)
    d, score = compare(PRIMARY[1], 124, obs, b)
    assert score["status"] == "scored" and score["outer_abs_median_s"] == 0
    assert d.one_error_s.min() > 700
    assert compare(PRIMARY[1], 124, obs.head(4), b)[1]["status"] == "insufficient coverage"


def test_gaia_only_absolute_clock():
    from eclipsetiming.core import DAY, targets
    from eclipsetiming.orbit import orbit
    from eclipsetiming.profile_timing import phase

    d = table("profile-crossings", RESULTS)
    fits, _ = locked(RESULTS)
    for tic in PRIMARY:
        p = fits[
            (fits.tic == tic) & (fits.model == "outer") & (fits["mask"] == "all") & (fits.excluded == -1)
        ].iloc[0]
        s = d[(d.tic == tic) & (d.model == "outer") & (d["mask"] == "all")]
        t = s.crossing.to_numpy()
        theta = phase(t, p, orbit(targets().loc[tic], t)[0])
        assert_allclose(np.sin(2 * np.pi * theta), 0.0, atol=1.0e-7)
        assert np.array_equal(np.cos(2 * np.pi * theta) < 0, s.kind == "deep")
        assert_allclose((s.btjd - t) * DAY, s.delta_s, atol=0.001)


def test_main_timing_from_held_out_sector_errors():
    from eclipsetiming.orbit import summaries

    visits = table("profile-sectors", RESULTS)
    summary = table("profile-timing", RESULTS)
    events = table("events", DERIVED)
    for tic in PRIMARY:
        actual = summaries(events, tic)
        for model in ("outer", "one"):
            w = visits[
                (visits.tic == tic)
                & (visits["mask"] == "all")
                & (visits.model == model)
                & (visits.kind == "deep")
            ]
            p = summary[
                (summary.tic == tic)
                & (summary["mask"] == "all")
                & (summary.model == model)
                & (summary.kind == "deep")
            ].iloc[0]
            assert np.array_equal(w.sector, actual.index)
            assert_allclose(w.offset, actual.offset)
            assert len(w) == p.sectors and w.season.nunique() == p.seasons
            for label in ["linear", "gaia", "fit"]:
                err = w[label + "_error_s"]
                assert np.sqrt(np.mean(err**2)) == pytest.approx(p[label + "_rms_s"])
            assert np.sum(abs(w.gaia_error_s) < abs(w.linear_error_s)) == p.improved
            if model == "outer":
                assert p.improved == p.sectors


def test_width_gains_and_unusual_transits():
    detail = table("profile-width-predictions", RESULTS)
    summary = table("profile-broadening", RESULTS)
    for r in summary[summary.comparison == "outer"].itertuples():
        q = detail[
            (detail.tic == r.tic)
            & (detail["mask"] == r.mask)
            & (detail.model == r.model)
            & (detail.power == r.power)
        ]
        err = (q.observed - q.outer) ** 2
        ref = (q.observed - q.short) ** 2
        assert (len(q), q.group.nunique()) == (r.n, r.groups)
        assert 100 * (1 - err.sum() / ref.sum()) == pytest.approx(r.gain_pct, abs=1e-6)
    ranks = table("broad-ranks", RESULTS)
    flagged = ranks.loc[ranks.width_outlier]
    assert len(ranks) == 30
    assert flagged.valid.all() and set(flagged.outlier_status) == {2}
    assert set(flagged.held_block_rank) == set(flagged.measured_rank) == {1, 2, 3}
    rejected = table("broad-timing", RESULTS)
    clock = rejected[(rejected.source == "outer") & (rejected.kind == "deep")].iloc[0]
    assert clock.scale > 0 and clock.gaia_rms_s > clock.linear_rms_s


def test_historical_checks_use_the_original_wasp_samples():
    base = table("wasp-sensitivity", RESULTS)
    original = base[(base.setting == "slope") & (base.year == "all")].set_index("series").sort_index()
    fits = table("profile-wasp", RESULTS)
    refit = fits[(fits.model == "tess") & (fits.omitted == -1)].set_index("sample").sort_index()
    assert original.index.equals(refit.index)
    cols = original.columns[2:]
    assert_allclose(original[cols], refit[cols], atol=1e-9)
