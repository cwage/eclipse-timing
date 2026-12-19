"""Checks on the published clip's supporting measurements and controls."""

import numpy as np
import pytest

from eclipsetiming.comparison_profiles import inputs
from eclipsetiming.core import BJD0, DERIVED, RESULTS, table
from eclipsetiming.original import CYCLE, EPOCH, HOURS, PERIOD, SOURCE, TIC, design, fold, free
from eclipsetiming.original_checks import basis, blocks, catalog
from eclipsetiming.original_profiles import fix, select
from eclipsetiming.spectra import Spectra


def test_video_and_counts():
    a = table("original-light", DERIVED)
    assert len(a) == 702 and a.sector.eq(97).all()
    assert np.allclose(a.hour, (a.bjd_tdb - EPOCH - CYCLE * PERIOD) * 24, atol=0.00013)
    assert np.allclose(np.diff(a.hour) * 3600, 200, rtol=0.001)
    assert a.hour.between(-2.5, HOURS + 2.5).sum() == 435
    e = table("original-dips", DERIVED)
    assert not e.duplicated(["phase", "orbit"]).any()
    assert e.groupby("phase").size().tolist() == [145, 144, 146, 147]
    m = e[e.orbit.isin([CYCLE, CYCLE + 1])]
    assert np.allclose(m[m.phase == 0].fixed_pct, [3.49, 3.56], atol=0.005)
    assert np.allclose(m[m.phase == 0.5].fixed_pct, [0.61, 0.51], atol=0.005)


def test_phase_in_days_and_hours_including_two_orbits():
    t = EPOCH + PERIOD * np.array([-1.0, -0.75, -0.5, 0.0, 0.5, 1.0, 1.25])
    assert np.allclose(design(fold(t))[:, 1], [0, 1, 0, 0, 0, 0, 1])
    zero = np.zeros_like(t)
    x, _ = basis(t, zero, zero, "double")
    assert np.allclose(x[:, 2], np.cos(np.pi * (t - EPOCH) / PERIOD))
    assert x[-2, 2] == pytest.approx(-x[3, 2])
    x, _ = basis(t, zero, zero, "half")
    assert np.allclose(x[:, 1], np.sin(4 * np.pi * (t - EPOCH) / PERIOD))


@pytest.mark.usefixtures("replay_data")
def test_speeds_and_independent_search():
    d = table("original-speeds", DERIVED).sort_values("bjd_tdb")
    sp = Spectra.load(TIC)
    assert d.source_id.eq(SOURCE).all()
    assert len(sp.t) == len(d) == 44
    assert np.array_equal(sp.transit, d.transit_id.astype("int64"))
    assert np.allclose(sp.t, d.bjd_tdb - BJD0, rtol=0, atol=5.1e-6)
    assert np.allclose(sp.v, d.v_catalog)
    assert len(np.unique(blocks(sp.t))) == 6
    assert round(1440 * free(sp.t, sp.v)[0]) == round(1440 * PERIOD) == 1150


def test_csv_period_without_the_spectrum_archive():
    d = table("original-speeds", DERIVED)
    assert len(d) == 44
    for y in [d.v_catalog, d.v_combined]:
        assert round(1440 * free(d.bjd_tdb, y.to_numpy())[0]) == round(1440 * PERIOD) == 1150
    q = table("original-motion", RESULTS)
    assert np.max(abs(q.delta_s)) < 1.1
    t = d.bjd_tdb.to_numpy() - BJD0
    # Recovery of a different input period must not be pulled to the TESS choice.
    other = 1.17906
    assert free(t, np.sin(2 * np.pi * t / other))[0] == pytest.approx(other, abs=1.0e-6)


@pytest.mark.usefixtures("replay_data")
def test_line_exclusion_is_real():
    d = inputs(TIC, catalog())
    a = fix(d)
    train, test = select(a, 1, True), select(a, 1, False)
    assert np.all(train.weight[1] == 0)
    assert np.all(test.weight[[0, 2]] == 0)
    assert np.array_equal(train.weight + test.weight, a.weight)
    assert np.allclose(a.u, -np.sin(2 * np.pi * (d.t + BJD0 - EPOCH) / PERIOD))


def test_predictions_have_no_duplicated_dates():
    f = table("original-forecasts", RESULTS)
    for _, d in f.groupby("label"):
        assert len(d) == 44 and d.transit_id.is_unique
        assert np.all(d.groupby("block").size().to_numpy() == [13, 9, 10, 3, 2, 7])
        assert np.linalg.norm(d.observed - d.free) < np.linalg.norm(d.observed - d.constant)
    p = table("original-blocks", RESULTS)
    assert len(p) == 14
    assert p.diff_s.abs().max() < 1.5
