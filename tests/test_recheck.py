"""Known examples and independent checks of the second set of timing results."""

import numpy as np
import pandas as pd
import pytest

from eclipsetiming import excess, roberts, velocity_clock
from eclipsetiming.core import DAY, DERIVED, RESULTS, table
from eclipsetiming.crosscheck import forecast_values
from eclipsetiming.excess_pixels import local
from eclipsetiming.orbit import gaia_days
from eclipsetiming.roberts_data import checksum
from eclipsetiming.speed import slopes


def test_gaia_epoch():
    from eclipsetiming.orbit import EPOCH

    assert EPOCH.jd == roberts.J2017_5
    assert abs(gaia_days(EPOCH.tdb.jd - 2457000)) < 1.0e-9


def test_fits_blocks():
    assert checksum(bytes.fromhex("11111111eeeeeeee"))
    assert checksum(bytes.fromhex("ffffffffffffffff"))
    assert not checksum(bytes.fromhex("11111111eeeeeeed"))


@pytest.mark.usefixtures("replay_data")
def test_roberts_native():
    original = roberts.published()
    measured, _, _ = roberts.recover("native")
    np.testing.assert_array_equal(measured.n, original.n)
    assert np.max(abs(measured.tmid - original.tmid)) * DAY < 0.0001
    assert np.max(abs(measured.oc_d - original.oc_d)) * DAY < 1.0e-6
    assert np.max(abs(measured.err_d - original.err_d)) * DAY < 1.0e-6
    fit, _ = roberts.evaluate(measured)
    paper = table("roberts-tested", DERIVED).set_index("tic").loc[roberts.TIC]
    roberts.check_original(fit, paper)


@pytest.mark.usefixtures("replay_data")
def test_counterfactual_only_moves_four_clocks():
    a = roberts.light_curves("native")
    b = roberts.light_curves("late_only")
    assert set(a) == set(b)
    for sec, (t, f) in a.items():
        np.testing.assert_array_equal(f, b[sec][1])
        discrepancy = abs(t - b[sec][0]).max() * DAY
        assert discrepancy > 90 if sec in roberts.LATE else discrepancy == 0
    results = table("roberts-replay", RESULTS)
    assert not results.selected.any()
    assert results.loc[results["mode"] == "late_only", "fixed_A_s"].item() == pytest.approx(
        67.00725, abs=1.0e-4
    )


def test_offset_at_phase_wrap():
    nodes = (0.5 + np.arange(200)) / 200
    model = roberts.folded_model(nodes, np.cos(2 * np.pi * nodes))
    phase = np.arange(297) / 297
    shifted = np.interp(phase - 0.00982, *model)
    assert roberts.offset(phase, shifted, model)[0] == pytest.approx(0.00982, abs=1.0e-6)


def test_velocity_estimator_independent_of_eclipse_clock():
    t = np.sort(np.random.default_rng(752).uniform(0, 1500, 70))
    v = 13 * np.cos(2 * np.pi * t / 294)
    path = 180 * np.sin(2 * np.pi * t / 294)
    freq = 1.038
    coeff = -1.65
    y = 12 + 56 * np.cos(2 * np.pi * (t - path * coeff / DAY) * freq + 0.27) + coeff * v
    fit = velocity_clock.iteration(t, y, path, v, freq + 0.00005, 0.0003)
    assert fit["converged"]
    assert fit["scale"] == pytest.approx(coeff, abs=1.0e-6)
    assert fit["inner_fit_days"] == pytest.approx(1 / freq, abs=1.0e-8)


def test_omitted_season_matches_plotted_curve():
    _, a, _ = forecast_values()
    assert 0.92 < a < 0.93
    data = table("velocity-timing", RESULTS)
    assert len(data) == 24
    assert (data.seasons < 4).equals(data.gaia_rms_s.isna())
    # No training velocities need to be inferred from timing observations.
    primary = data.query("tic==289095474 and kind=='deep'").iloc[0]
    assert primary.scale * primary.free_scale < 0
    assert primary.improved == 0


def test_slope_does_not_use_mean_time():
    t = np.arange(0, 24, 0.6)
    elapsed = (t * 5.4) * DAY / 299792.458
    np.testing.assert_allclose(slopes(t, elapsed - 250), [5.4, 5.4], atol=1.0e-9)
    elapsed[4] += 1500.0
    assert slopes(t, elapsed)[0] == pytest.approx(5.4)
    with pytest.raises(ValueError):
        slopes(t[::-1], elapsed)


def test_phase_reference_excludes_target_and_gaps():
    cadence = np.arange(0, 18, 0.01)
    q = cadence[(cadence < 6) | (cadence > 6.1)]
    f = np.sin(2 * np.pi * q)
    at = np.argmin(abs(q - 9.05))
    truth = f[at]
    f[at] += 1.0
    plan = excess.other_cycles(q, 0.01, np.array([at]))
    assert excess.reference(f, plan)[0] == pytest.approx(truth)
    assert plan[-1].sum() == 16


def test_local_filter_and_aperture_consistency():
    t = np.arange(201) * excess.SAMPLE
    signal = np.cos(22 * t) * 0.2
    signal[97:104] += 5.0
    ids, values, _ = excess.filter_visit(t, signal, 3)
    assert 97 <= ids[np.argmax(values)] <= 103
    center, base = local(t, t[100])
    assert center.sum() == 7 and base.sum() == 36 and not (center & base).any()
    data = table("excess-pixels", RESULTS)
    scans = table("excess-peaks", RESULTS)
    selected = scans[(scans.width == 7) & (scans["rank"] == 1)]
    assert len(selected) == 16
    both = pd.merge(data, selected, on=["tic", "sector", "sign"], validate="one_to_one")
    np.testing.assert_allclose(both.light_ppt, both.excess_ppt, atol=1.0e-7)
    effect = table("excess-influence", RESULTS)
    orig = effect.query("source=='late_only'")
    assert orig.gaia_rms_s.max() - orig.gaia_rms_s.min() < 0.4


def test_s114_signed_forecast():
    from eclipsetiming.score import compare_signed, signed_forecast

    plan = signed_forecast().query("planned_sector==114")
    assert plan.groupby("kind").size().to_dict() == {"deep": 47, "shallow": 48}
    assert plan.max_omit_shift_s.max() < 0
    observed = plan[["tic", "cycle"]].assign(sector=114, btjd=plan.btjd_velocity)
    _, report = compare_signed(observed)
    assert report.velocity_abs_median_s.max() < 0.001
    assert report.constant_abs_median_s.min() > 64
    _, short = compare_signed(observed.head(7))
    assert (short.status == "insufficient coverage").all()
    with pytest.raises(ValueError):
        compare_signed(observed.assign(cycle=-99).head(1))
