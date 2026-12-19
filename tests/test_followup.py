"""Regression and injection tests for the extended comparison and its limitations."""

import numpy as np
import pytest

from eclipsetiming.activity import TIC
from eclipsetiming.activity_transfer import Visit, evaluate, model
from eclipsetiming.catalogue_orbit import LEAD, component
from eclipsetiming.cohort_fetch import select
from eclipsetiming.cohort_pixels import forecasts
from eclipsetiming.core import DAY, DERIVED, PRIMARY, RESULTS, C, table
from eclipsetiming.orbit import gaia_days, rms
from eclipsetiming.oscillation import sincos
from eclipsetiming.physical import companion, mass_function
from eclipsetiming.prior import parse
from eclipsetiming.survey_spectra import outer_search


def test_conditional_mass_function():
    assert mass_function(1.0, 365.2569) == pytest.approx(1.0, rel=2.0e-5)
    for inc in [12, 45, 90, 150]:
        f = 0.18
        pair = 1.65
        m = companion(f, inc, pair)
        assert m > f
        assert m**3 * np.sin(np.deg2rad(inc)) ** 3 / (m + pair) ** 2 == pytest.approx(f)
    z = table("light-time", RESULTS).set_index("tic")
    assert set(z.index) == set(PRIMARY)
    np.testing.assert_allclose(z.loc[list(PRIMARY), "function_solar"], [0.12943, 0.30429], atol=0.00002)
    assert (z.function_lo < z.function_solar).all()
    assert (z.function_hi > z.function_solar).all()


def test_variable_light_survives_omission_and_preserves_times():
    r = table("variation-validation", RESULTS)
    assert r.n.sum() == 64145
    assert len(r) == 7
    assert (r.cv_gain_pct > 0).all()
    assert np.all(np.abs(r.phase_error_cycles) < 0.1)
    a = table("variation-impact", RESULTS)
    deep = a[a.eclipse == "deep"]
    assert set(deep.kind) == {"original", "global", "per_sector"}
    assert deep.max_sector_change_s.max() < 1
    assert deep.gaia_rms_s.max() < 22


def test_survey_selection_and_rejections():
    d = table("cohort-catalogue", DERIVED)
    assert (len(d), d.source_id.nunique()) == (3182, 3111)
    chosen = select(d)
    assert (len(chosen), chosen.source_id.nunique()) == (163, 159)
    t = table("cohort-index", DERIVED)
    assert len(t) == 893 and t.tic.nunique() == 155
    assert t.sector.max() == 96 and not t.duplicated(["tic", "sector"]).any()
    rv = table("cohort-rvs", DERIVED)
    assert len(rv) == 5081 and rv.source_id.nunique() == 158
    assert not rv.duplicated(["transit_id", "source_id"]).any()
    s = table("cohort-stars", RESULTS)
    assert len(s) == 159
    assert s[s.accepted].groupby("eclipse_flag").size().to_dict() == {False: 46, True: 51}
    strict = table("cohort-selection", RESULTS)
    relaxed = table("cohort-relaxed-selection", RESULTS)
    assert len(strict) == len(relaxed) == 97
    assert set(strict[strict.timings].tic) == set(forecasts().index)
    assert len(forecasts()) == 7 and set(forecasts("extra").index) == {TIC, 374017545}
    assert set(relaxed[relaxed.timings].tic) - set(strict[strict.timings].tic) == {TIC, PRIMARY[0]}
    assert not relaxed.loc[relaxed.tic == 374017545, "timings"].item()


def test_new_sectors_separate_from_retrospective_fits():
    for key, one, ids, wins in [
        ("cohort", 364112579, [100, 101, 102, 103], 3),
        ("extra", TIC, [97, 98], 1),
    ]:
        d = table(key + "-predictions", RESULTS)
        later = d[d["sample"] == "later"]
        assert list(later.sector) == ids and set(later.tic) == {one}
        assert (abs(later.wide_s) < abs(later.fixed_s)).sum() == wins
        assert later.enough.all()
        assert min(ids) > forecasts(key).loc[one].last_tars
    r = table("extra-pixel-fits", RESULTS)
    assert r.loc[r.tic == 374017545, "wide_rms_s"].isna().all()
    v = table("cohort-pixel-fits", RESULTS)
    mismatch = v[v.tic == 14207118].set_index("kind")
    assert mismatch.loc["deep", "scale"] * mismatch.loc["shallow", "scale"] < 0
    assert mismatch.loc["shallow", "improved"] == 0


@pytest.mark.parametrize("suffix", ["", "2"])
def test_published_delay_derivative_and_velocity_convention(suffix):
    sb = table("spectroscopic-orbit", DERIVED).iloc[0]
    t = np.linspace(-1000.0, 2600.0, 29)
    h = 0.000025
    forward = component(sb, t + h, suffix)[0]
    reverse = component(sb, t - h, suffix)[0]
    expected = component(sb, t, suffix)[1]
    np.testing.assert_allclose((forward - reverse) * C / (2 * h * DAY), expected, atol=3.0e-6)
    data = table("published-velocities", RESULTS)
    days = gaia_days(data.btjd.to_numpy())
    prediction = sb.center_of_mass_velocity + component(sb, days, "")[1] + component(sb, days)[1]
    assert len(data) == 32 and set(data.source_id) == {str(sb.source_id)}
    assert rms(data.radial_velocity - prediction) < 2.65


def test_published_signed_delay():
    d = table("published-transfer", RESULTS)
    a = d[d.kind == "deep"].set_index("model")
    assert a.loc["spectroscopy", "improved"] == 12
    assert a.loc["reversed", "improved"] == 0
    assert 34 < a.loc["spectroscopy", "cv_rms_s"] < 35
    assert a.loc["reversed", "cv_rms_s"] > a.loc["constant", "cv_rms_s"]
    assert d.query("kind=='shallow' and model=='spectroscopy'").improved.item() == 10
    detail = table("published-sectors", RESULTS)
    assert set(detail.tic) == {LEAD} and detail.group.nunique() == 5
    np.testing.assert_allclose(detail.constant_s, detail.fixed_s, atol=1.0e-7)


def test_outer_search_uses_inner_period_without_known_outer_orbit():
    rng = np.random.default_rng(42)
    t = np.sort(rng.uniform(10, 1800, 135))
    inner_day = 1.57
    y = 25 + 70 * np.sin(2 * np.pi * t / inner_day) + 10 * np.cos(2 * np.pi * t / 324.1 + 0.4)
    p, error = outer_search(t, y, inner_day)
    assert p == pytest.approx(324.1, abs=0.0001)
    assert error < 1.0e-5
    r = table("survey-spectra", RESULTS)
    test = r[r.inner_model == "timed"]
    assert len(test) == 18
    for tic in (LEAD, 364112579):
        row = test[test.tic == tic]
        assert (row.improved_blocks == 6).all()
        assert (row.omit_min > 0).all()
    bad = test[test.tic == PRIMARY[1]]
    assert (bad.improved_blocks == 0).all()
    assert (bad.A_velocity * bad.A_TARS < 0).all()


def test_period_transfer_fits_only_training_visit():
    b = np.array([1.7, 0.9])
    frequency = 1.1732
    visits = []
    for i in [0, 1]:
        t = 2000 + i * 370 + np.linspace(0.1, 18, 101)
        q = np.linalg.qr(np.column_stack([np.ones_like(t), t - t.mean()]), mode="reduced")[0]
        y = sincos(t, frequency) @ b
        visits.append(Visit(i, i, t, q, y - q @ (q.T @ y)))
    opt, _ = model(visits[:1], frequency)
    np.testing.assert_allclose(opt, b, atol=1.0e-12)
    assert evaluate(visits[1:], frequency, opt)["gain_pct"] == pytest.approx(100)
    assert evaluate(visits[1:], frequency, -opt)["gain_pct"] == pytest.approx(-300)


def test_activity_counterexample_and_recovery():
    d = table("activity-seasons", RESULTS)
    assert len(d) == 12 and d.n_improved.sum() == 0
    assert (d.groupby("mask_sigma").n_sectors.sum() == 41).all()
    control = table("activity-control", RESULTS)
    assert len(control) == 8
    assert np.all(control.n_improved == control.n_sectors)
    assert max(abs(control.period_day - control.injected_period)) * DAY < 1.0
    pairs = table("survey-pairs", RESULTS)
    pairs = pairs[pairs.tic == TIC]
    assert len(pairs) == 13 and pairs.outside.sum() == 8 and pairs.cluster.nunique() == 9


def test_infrared_flags_and_forecast():
    data = table("infrared-flags", RESULTS)
    assert np.all(data.suspect_rotation == data.n)
    assert set(data[data.rv_suspect].n) == {7}
    r = table("infrared-scores", RESULTS)
    for _, d in r.groupby("time_scale"):
        assert (d.n == 12).all()
        assert d.loc[d.rms_kms.idxmin(), "model"] == "inner"
        assert d[d.model == "inner"].correlation.item() > 0.99


def test_catalogue_results_preserve_source_keys_and_misses():
    d = table("prior-counts", DERIVED)
    assert len(d) == 12 * 12 and d.tic.nunique() == 12
    m = table("prior-matches", DERIVED)
    assert len(m) == d.rows.sum()
    sel = m[m.source == "J/A+A/692/A247/table1"]
    assert set(sel.identifier) == {"4655298456380769024", "5789193535043024256"}
    assert m[(m.source == "B/vsx/vsx") & (m.tic == 461772368)].shape[0] == 2
    with pytest.raises(ValueError):
        parse(b"#Name: J/ApJS/1\n#ERROR: request failed", "J/ApJS/1")
    with pytest.raises(ValueError):
        parse(b"An error occurred", "I/358/veb")
