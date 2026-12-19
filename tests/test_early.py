"""Independent arithmetic on the forecasts, fluxes and offline display."""

import base64
import json

import numpy as np
import pytest
from numpy.testing import assert_allclose

from eclipsetiming.core import DAY, DERIVED, PRIMARY, RESULTS, ROOT, table
from eclipsetiming.early import TEST, TRAIN, Dip, Shape
from eclipsetiming.frames import selected, validate
from eclipsetiming.profile_forward import forecast


def test_no_look_ahead():
    n = np.arange(16)
    g = n // 2
    x = np.column_stack((np.ones(len(n)), n))
    delay = np.sin(n)
    y = 112 + 3 * n + delay
    err = forecast(x, y, g, delay)
    assert np.isnan(err[:6]).all()
    assert_allclose(err[6:], 0, atol=1e-10)
    y[g >= 5] += np.arange(6) + 100
    changed = forecast(x, y, g, delay)
    assert_allclose(changed[:10], err[:10], equal_nan=True)
    assert_allclose(changed[10:12], [100, 101])


@pytest.mark.parametrize("shape", ["trapezoid", "gaussian"])
@pytest.mark.parametrize("dt", [0.002, 0.0175])
def test_uneven_sampling(shape, dt):
    model = Shape(shape, 0.01, 0.04)
    x = np.arange(-0.128, 0.130, dt)
    x = np.delete(x, [1, 7])
    true = 0.031
    y = 0.85 + x - 9 * x * x - 0.03 * model(x - true, dt)
    d = Dip(x, y, dt, model)
    assert d.measure() == pytest.approx(true, abs=1e-7)
    assert d.loss(true) < 1e-19 < d.loss(-true)


def test_early_clock_rebuilt_without_late_measurements():
    clocks = selected("clocks")
    early = selected("training")
    late = selected("events")
    assert not early.bound.any() and not late.bound.any()
    assert len(late[late.model == "constant"]) == 181
    assert not early.duplicated(["tic", "sector", "cycle"]).any()
    for tic in PRIMARY:
        s = early[early.tic == tic].groupby("sector")[["cycle", "z_s", "offset_s"]].median()
        e = late[late.tic == tic]
        assert list(s.index) == list(TRAIN[tic])
        assert set(e.sector) == set(TEST[tic])
        assert max(s.cycle) < min(e.cycle)
        for p in clocks[clocks.tic == tic].itertuples():
            y = s.offset_s - p.scale * s.z_s
            slope, intercept = np.polyfit(s.cycle, y, 1)
            assert_allclose([slope, intercept], [p.period_adjust_s, p.epoch_adjust_s], atol=2e-7)
            w = e[e.model == p.model]
            pred = intercept + w.cycle * slope + p.scale * w.z_s
            assert_allclose(w.forecast_s, pred, atol=2e-6, rtol=0)
            assert_allclose(
                w.predicted_btjd, p.epoch + w.cycle * p.period + pred / DAY, atol=2e-8, rtol=0
            )


def test_brightness_comparison_keeps_identical_samples():
    d = table("early-events", RESULTS)
    keys = ["tic", "source", "shape", "sector", "cycle"]
    for col in ["n", "offset_s", "best_loss", "bound"]:
        assert (d.groupby(keys)[col].nunique() == 1).all()
    assert (d.fixed_loss >= d.best_loss - 1e-6).all()
    agg = (
        d.groupby(keys[:-1] + ["model"])
        .agg(med=("error_s", "median"), loss=("fixed_loss", "sum"), samples=("n", "sum"))
        .unstack()
    )
    assert len(agg) == 36
    assert (agg.med.outer.abs() < agg.med.constant.abs()).all()
    assert (agg.loss.outer < agg.loss.constant).all()
    assert (agg.samples.outer == agg.samples.constant).all()
    # The original chronological series is a different experiment, with updates.
    seen = table("profile-forward", RESULTS)
    w = seen[seen.kind == "deep"]
    assert len(w) == 9 and (w.outer_s.abs() < w.constant_s.abs()).all()


@pytest.mark.usefixtures("replay_data")
def test_displayed_exposures_against_the_original_aperture_series():
    # Read the actual bytes delivered to the viewer, independently of its renderer.
    data = (
        (ROOT / "eclipses.html")
        .read_text()
        .split('type="application/json">', 1)[1]
        .split("</script>", 1)[0]
    )
    visits = json.loads(data)
    assert len(visits) == 9
    curves = events = 0
    with np.load(DERIVED / "curves.npz", allow_pickle=False) as archive:
        for visit in visits:
            mask = np.zeros(169, bool)
            mask[visit["mask"]] = True
            name = "t{}_s{}".format(visit["tic"], visit["sector"])
            t, flux = archive[name][:, :2].T
            for e in visit["eclipses"]:
                pixels = np.frombuffer(base64.b64decode(e["frames"]), dtype="<f4").reshape((-1, 13, 13))
                sequence = np.asarray(e["t"])
                start = int(np.searchsorted(t, sequence[0] - 1e-8))
                rows = slice(start, start + len(sequence))
                assert_allclose(sequence, t[rows], rtol=0, atol=1e-9)
                assert_allclose(e["f"], 100 * flux[rows] / np.median(flux), rtol=0, atol=6e-7)
                assert_allclose(e["counts"], flux[rows], rtol=0, atol=6e-6)
                assert validate(pixels, mask.reshape(13, 13), flux[rows]).max() < 0.032
                quiet = np.frombuffer(base64.b64decode(e["quiet"]), dtype="<f4").reshape((13, 13))
                outside = (
                    abs((sequence - e["zero"]) * DAY - e["measured"]) > 0.075 * visit["period"] * DAY
                )
                assert outside.sum() == e["outside"]
                assert_allclose(quiet, np.nanmedian(pixels[outside], axis=0), atol=1e-5)
                events += 1
                curves += len(sequence)
    assert (events, curves) == (181, 20275)


def test_invalid_pixel_sum_is_rejected():
    frame = np.zeros((2, 13, 13))
    mask = np.zeros((13, 13), bool)
    mask[6, 6] = True
    with pytest.raises(ValueError, match="Aperture sum"):
        validate(frame, mask, np.ones(2))


def test_rolling_comparison_and_shared_photons():
    x = table("early-check-events", RESULTS)
    d = x[(x.source == "aperture") & (x["shape"] == "trapezoid") & (x.weight == "sector")]
    fixed = d[(d["mode"] == "fixed") & (d.training_seasons == 3)]
    updated = d[d["mode"] == "updating"]

    def scores(y):
        assert (y.sector > y.train_end).all()
        assert not y.duplicated(["tic", "sector", "cycle"]).any()
        grouped = y.groupby(["tic", "sector"])[["constant", "outer"]].median()
        assert (grouped.outer.abs() < grouped.constant.abs()).all()
        return set(zip(y.tic, y.sector, y.cycle, strict=True))

    assert scores(fixed) == scores(updated)
    assert len(fixed) == 181
    assert sum(abs(fixed.outer) < abs(fixed.constant)) == 181
    assert sum(abs(updated.outer) < abs(updated.constant)) == 170
    assert (fixed.free.abs() < fixed.constant.abs()).all()
    control = x[
        (x.source == "aperture")
        & (x["shape"] == "trapezoid")
        & (x.weight == "season")
        & (x["mode"] == "updating")
    ]
    visits = control.groupby("sector")[["constant", "outer"]].median().abs()
    assert list(visits.index[visits.constant <= visits.outer]) == [85]


def test_clock_fit_is_not_scored_against_its_own_training():
    from eclipsetiming.early_checks import errors

    data = selected("training").assign(season=1)
    with pytest.raises(ValueError, match="overlaps"):
        errors(data, data, 1.0, "event")


def test_individual_predictions_and_sample_loss():
    later = table("early-events", RESULTS)
    frame = later.pivot(
        index=["tic", "source", "shape", "sector", "cycle"],
        columns="model",
        values=["error_s", "fixed_loss"],
    )
    assert (frame.error_s.outer.abs() < frame.error_s.constant.abs()).all()
    assert (frame.fixed_loss.outer < frame.fixed_loss.constant).all()
    assert len(frame) == 2 * (181 + 196)
