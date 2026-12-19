"""Check sign, time standards, missing frames and the HP Aur historical control."""

import numpy as np
import pytest

from eclipsetiming.core import DAY, DERIVED, RESULTS, table
from eclipsetiming.hpaur import LITERATURE, delay, symmetry
from eclipsetiming.qlp import associate, locate


def test_irwin_zero_point_is_constant():
    s = table("hpaur", LITERATURE).iloc[0]
    t = np.linspace(s.periastron_hjd, s.periastron_hjd + 5 * s.outer_d, 101)
    d = (delay(s, t) - delay(s, t, False)) * DAY
    np.testing.assert_allclose(d, -69.30214437, atol=0.00001)
    old = table("hpaur-convention", RESULTS)
    assert len(old) == 10
    assert np.mean(old.centred_s**2) < np.mean(old.focus_s**2)


def test_mirror_dip_ignores_linear_trend_and_refuses_gap():
    phase = np.linspace(-0.095, 0.095, 221)
    dt = np.median(np.diff(phase))
    true = 0.0035
    y = 1 - 0.45 * np.exp(-0.5 * ((phase - true) / 0.014) ** 2) + 0.2 * phase
    assert symmetry(phase, y, dt) == pytest.approx(true, abs=0.00001)
    ok = abs(phase) > 0.015
    assert symmetry(phase[ok], y[ok], dt) is None


def test_hpaur_uncorrected_times_and_clock_alternatives():
    clocks = table("hpaur-clocks", RESULTS)
    rows = clocks[(clocks.kind == "deep") & (clocks.method == "retained")].set_index("clock")
    assert rows.loc["published", "events"] == 50
    assert rows.loc["published", "centred_rms_s"] < 12
    assert 51 < rows.loc["published", "rms_s"] < 54
    assert rows.loc["reversed", "rms_s"] > rows.loc["linear", "rms_s"] > 140
    pairs = table("hpaur-pairs", RESULTS)
    deep = pairs[pairs.kind == "deep"]
    assert deep.changed_s.notna().sum() == 35 and deep.asymmetry_s.notna().sum() == 47
    assert deep.asymmetry_s.abs().median() < 2.0
    q = table("hpaur-sensitivity", RESULTS)
    assert np.allclose(q[q.field == "hjd_tdb"].difference_s, 69.184, atol=0.01)


def test_frame_alignment_can_skip_frames_but_cannot_invent_one():
    t = 4127.0 + np.array([0, 1, 2, 4, 5, 9]) * 200 / DAY
    np.testing.assert_array_equal(associate(t, np.array([40, 41, 45, 49])), [0, 1, 4, 5])
    for ids in ([0, 1, 3, 9], [0, 4, 4, 9], [0, 4, 10]):
        with pytest.raises(ValueError):
            associate(t, np.array(ids))
    with pytest.raises(ValueError):
        locate(np.array([t[0], t[0]]), t)


def test_actual_clock_checks_and_coverage():
    d = table("qlp-index", DERIVED)
    assert d.matches.sum() == 252792
    assert d.absent.sum() == 62 and d.loc[d.sector == 102, "absent"].item() == 62
    checks = table("qlp-clock", RESULTS)
    assert checks.spoc_n.sum() == 105219 and checks.spoc_missing.sum() == 1
    assert checks.spoc_max_abs_s.max() < 0.008
    before = checks[checks.sector < 99]
    assert len(before) == 16
    np.testing.assert_allclose(before.median_s, 2 - 0.02 * before.ccd, atol=0.002)
    affected = checks[checks.sector >= 99]
    assert len(affected) == 7
    assert affected.qlp_span_s.max() < 0.003
    assert affected.target_span_s.min() > 99
    assert affected.spoc_n.sum() == 0


def test_flux_and_time_effects_are_distinct():
    events = table("qlp-events", RESULTS)
    selected = events[(events.series == "sap") & (events.sector >= 99)]
    assert len(selected) == 166 and not selected["bound"].any()
    np.testing.assert_allclose(selected.qlp_s - selected.retimed_s, selected.clock_s, atol=1.0e-7)
    assert (selected.clock_s - selected.near_clock_s).abs().max() < 0.38
    worst = selected.loc[selected.flux_s.abs().idxmax()]
    assert worst.tic == 135422623 and worst.cycle == 1723
    flagged = table("coverage", RESULTS)
    assert flagged[(flagged.tic == worst.tic) & (flagged.cycle == worst.cycle)].flag.item()
    a = selected[selected.tic == 360951739]
    assert len(a) == 14 and abs(a.retimed_s.median() - a.custom_s.median()) < 7.0
    assert a.qlp_s.median() < -765 and -722 < a.retimed_s.median() < -719
