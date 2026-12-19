"""Time standards, velocity direction, narrow windows and untouched test nights."""

import numpy as np
import pytest
from astropy.time import Time

from eclipsetiming.core import DERIVED, RESULTS, C, table
from eclipsetiming.hi_halpha import V, basis, projected, scan
from eclipsetiming.hi_halpha_transfer import predict
from eclipsetiming.hi_mrs import stamp
from eclipsetiming.hi_mrs_data import join_inputs, predictions
from eclipsetiming.hi_mrs_profile import kernel, used
from eclipsetiming.hi_mrs_relative import compare, smooth_signal
from eclipsetiming.hi_mrs_search import context, nights


def test_lmjm_conversion_and_visit_keys(tmp_path):
    assert abs((stamp(86793419, 1200) - Time("2023-11-24T21:09:00")).sec) < 1e-5
    times = table("hi-mrs-times", DERIVED)
    assert times.lmjm.is_unique
    assert times.signal.sum() == 8
    pred = predictions()
    assert not pred.duplicated(["obsid", "lmjm", "model", "midpoint"]).any()
    obs = join_inputs(pred).query("model=='pipeline' and midpoint=='lmjm' and signal")
    assert obs.groupby("obsid").size().tolist() == [2, 3, 3]
    assert (obs.visit_mask != 0).all() and (obs["mask"] == 0).sum() == 2
    assert np.max(np.abs(obs.b_dt_sec - obs.r_dt_sec)) > 1100
    assert len(obs) == len(table("hi-mrs-exposures", RESULTS))
    (tmp_path / "hi-mrs-predictions.csv").write_text("changed")
    with pytest.raises(ValueError, match="predictions changed"):
        predictions(tmp_path)


def spectrum(shift):
    v = np.arange(-4800.0, 4800.0, 6.0)
    lam = 5000 * np.exp(v / C)
    flux = np.ones_like(v)
    for center in (-2073.0, -543.0, -142.0, 258.0, 1549.0, 2401.0):
        flux -= 0.3 * np.exp(-0.5 * ((v - center - shift) / 24.0) ** 2)
    return np.stack([lam, flux, np.ones_like(v), np.zeros_like(v)])


@pytest.mark.parametrize("shift", [-121.3, 9.2, 158.8])
def test_known_shift_sign_masks_and_blocks(shift):
    a, b = spectrum(0.0), spectrum(shift)
    b[1, 750] = 2500
    b[3, 750] = 1
    (dv, corr), parts = compare(a, b, [4950, 5000])
    assert dv == pytest.approx(shift, abs=0.12)
    assert corr > 0.999
    assert all(abs(q[0] - shift) < 0.12 for q in parts)
    with pytest.raises(ValueError):
        smooth_signal(a[:, ::-1])


def test_absorption_avoids_hydrogen_and_normalization():
    lam = np.arange(6400, 6710, 0.2)
    hit = used(lam[None, :], "R")
    assert not hit[np.abs(lam - 6564.6) < 32].any()
    assert hit[np.abs(lam - 6450) < 10].all()
    for v in (0.0, 10.0, 54.7, 92.0):
        profile = kernel(v)
        assert profile.sum() == pytest.approx(1)
        np.testing.assert_allclose(profile, profile[::-1], atol=1e-12)
        assert profile.min() >= 0


def test_recover_moving_excess_with_changes_in_core():
    obs = context()
    assert np.array_equal(obs.obsid.unique(), np.sort(obs.obsid.unique()))
    np.testing.assert_allclose(nights(obs).sum(axis=1), 1)
    centre = obs.shared - obs.rv_lasp1 + 137.5 * np.sin(obs.phase * 2 * np.pi)
    extra = 0.027 * np.exp(-0.5 * ((V - centre.to_numpy()[:, None]) / 35) ** 2)
    y = (
        1
        - 0.29 * np.exp(-0.5 * (V / 121) ** 2)
        + extra
        + np.arange(8)[:, None] * (0.003 * np.exp(-0.5 * (V / 60) ** 2) + V * 1e-6)
    )
    curve = scan(obs, y)
    top = curve.loc[curve.match.idxmax()]
    assert top.k == 137.5
    assert top.excess_pct == pytest.approx(2.7, abs=1e-8)
    flat = projected(y - extra, basis())
    assert np.max(abs(flat)) < 1e-12


def test_held_out_night_cannot_select_template_or_amplitude():
    rng = np.random.default_rng(103)
    models = rng.normal(size=(25, 3, 250))
    obs = 0.23 * models[8] + rng.normal(size=250)
    for n in range(3):
        i, amp, old, forecast = predict(obs, models, n)
        assert i == 8 and amp == pytest.approx(0.23)
        np.testing.assert_allclose(forecast, obs[n], atol=1e-12)
        other = obs.copy()
        other[n] = 1000 * models[7, n]
        j, b, prev, new = predict(other, models, n)
        assert i == j and amp == b
        np.testing.assert_array_equal(prev, old)
        np.testing.assert_array_equal(new, forecast)
    check = table("hi-halpha-transfer", RESULTS).query("degree==0 and data=='native'")
    assert check.query("model=='fixed'").improved.sum() == 3
    assert check.query("model=='searched'").improved.sum() == 2
