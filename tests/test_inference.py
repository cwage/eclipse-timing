"""Ensure time splits and the spectral objective functions behave as intended."""

import numpy as np
import pytest
from numpy.testing import assert_allclose

from eclipsetiming import disentangle as fourier
from eclipsetiming import lines
from eclipsetiming.core import DAY, PRIMARY, C, targets
from eclipsetiming.score import compare, frozen
from eclipsetiming.spectra import CA, WAVE, Spectra
from eclipsetiming.timing import groups, validate
from eclipsetiming.wasp import GRID, optimum


def gradient(fun, x):
    h = np.eye(len(x)) * 1.0e-5
    return np.asarray([(fun(x + dx)[0] - fun(x - dx)[0]) / 2.0e-5 for dx in h])


def artificial_lines():
    rng = np.random.default_rng(4815)
    t = np.linspace(0, 1100, 20)
    phase = rng.random(len(t)) * 2 * np.pi
    velocity = 6 * np.sin(2 * np.pi * t / 700)
    a = 10.0 - 55.0 * np.sin(phase) + 1.8 * velocity
    b = 10.0 - 3.5 * velocity
    v = C * (WAVE[None, None, :] / CA[:, None, None] - 1)
    flux = 1 - np.sum(
        0.28 * np.exp(-0.5 * ((v - a[None, :, None]) / 44.0) ** 2)
        + 0.12 * np.exp(-0.5 * ((v - b[None, :, None]) / 19.0) ** 2),
        axis=0,
    )
    return (
        Spectra(np.arange(len(t)), t, a, np.ones_like(t), flux, 0.02 * np.ones_like(flux)),
        phase,
        velocity,
    )


def test_two_velocity_recovery():
    s = lines.prepare(*artificial_lines())
    val, x = lines.best(s, "slow")
    assert val < 1.0e-5
    assert_allclose(x, [10.0, 55.0, 1.8, 44.0, 19.0, -3.5], atol=0.003)


@pytest.mark.parametrize("case", list(lines.MODELS))
def test_line_gradient(case):
    s = lines.prepare(*artificial_lines())
    p = dict(gamma=8.0, K1=57.0, A=1.25, s1=47.0, s2=21.0, B=-3.1, K2=110.0)
    x = np.array([p[k] for k in lines.MODELS[case]])

    def fun(q):
        return lines.value_gradient(q, s, case)

    assert_allclose(fun(x)[1], gradient(fun, x), atol=2.0e-7, rtol=1.0e-5)


def test_fourier_gradient():
    s = fourier.prepare(*artificial_lines())
    x = np.array([54.0, 1.55, -3.3])
    m = fourier.paths(s, "slow")

    def fun(q):
        return fourier.value_gradient(q, s, m)

    assert_allclose(fun(x)[1], gradient(fun, x), atol=1.0e-7, rtol=1.0e-5)


def test_held_out_season_predictions_ignore_whole_test_block():
    o = targets().loc[PRIMARY[0]]
    n = np.array([0, 22, 320, 341, 680, 704, 1200, 1751])
    g = groups(o, n)
    assert g.tolist() == [0, 0, 1, 1, 2, 2, 3, 4]
    x = np.column_stack((np.ones(len(n)), n, np.sin(n / 123)))
    y = x @ np.array([100.0, -0.5, 70.0])
    assert_allclose(validate(x, y, g), 0, atol=1.0e-8)
    y[g == 2] += np.array([100.0, -32.0])
    assert_allclose(validate(x, y, g)[g == 2], [100, -32], atol=1.0e-8)


def test_forecast_join_by_cycle_and_signed_residual():
    df = frozen()
    o = targets().loc[PRIMARY[0]]
    x = df[(df.tic == o.name) & (df.planned_sector == 114)].head(7)
    times = x[["tic", "cycle"]].copy()
    residuals = np.array([-50, 60, -8, 3, -9, 10, 2])
    times["btjd"] = x.btjd_orbit + residuals / DAY
    scored, summary = compare(o.name, 114, times, df)
    assert summary["status"] == "scored"
    assert_allclose(scored.orbit_error_s, residuals, atol=1.0e-5)
    assert summary["orbit_abs_median_s"] == pytest.approx(2.0)
    assert summary["orbit_median_abs_s"] == pytest.approx(9.0)
    assert compare(o.name, 114, times.head(4), df)[1]["status"] == "insufficient coverage"
    with pytest.raises(ValueError, match="outside the forecast"):
        compare(o.name, 114, times.assign(cycle=-9000 - np.arange(7)), df)


def test_wasp_grid_does_not_fit_negative_dips():
    a = np.exp(-(((GRID[None, :, None] - np.array([18.0, -1.0])[:, None, None]) / 4) ** 2)) * np.ones(
        (1, 1, 5)
    )
    a[:, 4] = -3.0
    shifts, _ = optimum(a, np.ones_like(a), np.ones(5))
    assert_allclose(shifts, [18.0, -1.0])
