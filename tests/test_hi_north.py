"""Unit and integrity checks for spectra used to test both sets of short-period clocks."""

from dataclasses import replace

import numpy as np
import pytest
from scipy.optimize import nnls

from eclipsetiming.core import DERIVED, RESULTS, C, table
from eclipsetiming.hi_north_data import load, locked_predictions
from eclipsetiming.hi_north_figure import observations
from eclipsetiming.hi_north_fit import measurements, search, spikes
from eclipsetiming.hi_north_test import original
from eclipsetiming.hi_photosphere import detector, key
from eclipsetiming.hi_rvs_validate import predict
from eclipsetiming.hi_slow import positive, profile, setup
from eclipsetiming.spectra import CA


def test_northern_date_order_and_velocity_sign(tmp_path):
    dates = table("hi-north-times", DERIVED)
    assert dates.lmjm.to_list() == [84743709, 84743732, 84743755]
    assert dates.signal.sum() == 1 and dates.signal.iloc[-1]
    p = original(locked_predictions())
    assert len(p) == 12
    best = p[p.signal & (p.arm == "B")].set_index("model")
    assert best.loc["one", "velocity1"] == pytest.approx(22.0, abs=0.01)
    assert best.loc["outer", "separation"] == pytest.approx(72.32, abs=0.02)
    assert best.loc["outer", "velocity1"] > best.loc["outer", "velocity2"]
    (tmp_path / "hi-north-predictions.csv").write_text("altered")
    with pytest.raises(ValueError, match="changed"):
        locked_predictions(tmp_path)


@pytest.mark.usefixtures("replay_data")
def test_bad_pixels_and_spikes():
    arr = load()["B3_84743755"]
    wave, flux, iv, mask = arr
    assert np.all(np.diff(wave) > 0)
    flagged = spikes(arr, 6)
    j = np.argmin(abs(wave - 5277.64))
    assert flagged[j - 4 : j + 5].all() and mask[j] == 0
    normal = measurements(arr, "B", 84743755)
    clean = measurements(arr, "B", 84743755, limit=6)
    assert len(normal.y) - len(clean.y) == 35
    assert not np.isin(wave[flagged], clean.wave).any()
    assert not np.isin(wave[(iv <= 0) | (mask != 0)], normal.wave).any()
    assert abs(clean.basis.T @ clean.y).max() < 1e-9


@pytest.mark.usefixtures("replay_data")
def test_an_artificial_blue_velocity():
    arr = load()["B3_84743755"]
    p = measurements(arr, "B", 84743755, limit=6)
    model = key(7600)
    v = -56.55
    y = p.line(model, v, 64.2)
    r = search([replace(p, y=y)], model)
    assert r["velocity"] == pytest.approx(v, abs=0.05)
    assert r["width"] == pytest.approx(64.2, abs=0.1)
    assert r["factor"] == pytest.approx(1.0, abs=0.002)


@pytest.mark.usefixtures("replay_data")
def test_hydrogen_panel_and_excluded_window():
    v, flux, w, q = observations()
    use = abs(v) < 655
    assert np.median(1 / w[use]) == pytest.approx(0.0745, abs=0.0001)
    assert np.max(abs(q["one"][use] - q["outer"][use])) == pytest.approx(0.0114, abs=0.0001)
    assert len(v) == len(flux) == 407
    raw = load()["R3_84743755"]
    p = measurements(raw, "R", 84743755)
    assert not ((abs(C * np.log(p.wave / 6564.614))) <= 1300).any()


def test_detector_mean_projection():
    x = np.linspace(2, 3, 78)
    s = np.array([1.0, 4.0, 2.0, 0.8])
    a = np.random.default_rng(523).normal(size=(4, len(x)))
    d = detector("G", x, a, np.ones_like(a), s, order=3, motion=True)
    expected = d.project(a)
    assert np.max(abs(s @ expected)) < 1e-10
    assert np.max(abs(np.einsum("ij,ijk->ik", expected, d.basis))) < 1e-10
    assert np.allclose(d.project(a - a[0] + np.arange(4)[:, None] * x**3), expected)
    with pytest.raises(ValueError, match="Shared grid"):
        detector("G", x, a, a, s, order=3, motion=True)


@pytest.mark.usefixtures("replay_data")
def test_training_mean_excludes_test_values():
    track = setup(360951739)
    d = track.data
    keep = np.arange(len(track.t)) < 16
    zero = track.gamma
    k1, k2 = track.widths
    f = dict(strength1=0.5, strength2=0.2, width1=k1, width2=k2, gamma=zero)
    speed = [track.fast, track.B * track.slow]

    def get(q):
        return predict(q, keep, track.models, speed, f)

    errors = get(d)
    assert np.max(abs(d.scale[keep] @ errors[keep])) < 1e-10
    changed = d.depth.copy()
    changed[18, 16:20] += 1
    diff = get(replace(d, depth=changed)) - errors
    assert np.max(abs(diff[18])) > 1
    assert np.max(abs(np.delete(diff, 18, axis=0))) < 1e-12
    assert np.min(abs(C * (track.wave[:, None] / CA - 1))) > 380


def test_two_positive_columns_and_singular_case():
    rng = np.random.default_rng(217)
    a, b = rng.normal(size=(2, 149))
    for x, z in [(a, b), (a, a), (a, -a), (a, a * 0)]:
        for y in [rng.normal(size=len(a)), a + b, 0.8 * a - 0.6 * b, -0.9 * a]:
            f, w, reduction = positive(y, x, z)
            _, norm = nnls(np.column_stack([x, z]), y)
            assert min(f, w) >= 0
            assert np.linalg.norm(y - f * x - w * z) == pytest.approx(norm, abs=1e-9)
            assert reduction == pytest.approx(y @ y - norm**2, abs=1e-8)


@pytest.mark.usefixtures("replay_data")
def test_non_calcium_velocity_recovery_with_unknown_stationary_features():
    s = setup(360951739)
    y = 0.54 * s.sampled(0, s.fast) + 0.25 * s.sampled(1, 3.25 * s.slow)
    y += np.cos(s.wave * 33)[None, :]
    d = replace(s, data=replace(s.data, depth=y))
    r = list(profile(d))
    hit = max(r, key=lambda q: q["gain"])
    assert hit["B"] == 3.25
    assert hit["strength_slow"] == pytest.approx(0.25)
    assert hit["strength_fast"] == pytest.approx(0.54)
    assert next(item for item in r if item["B"] == 0)["gain"] == 0
    records = (
        table("hi-rvs-validation", RESULTS)
        .query("motion and other=='one' and case=='base' and region=='metals'")
        .set_index("tic")
    )
    assert records.loc[360951739, "wins"] == 6
    assert records.loc[289095474, "gain"] < 0
