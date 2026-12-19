"""Numerical tests with known answers, independent of the observed timings."""

import numpy as np
import pytest
from astropy.time import Time
from numpy.testing import assert_allclose

from eclipsetiming.astrometry import shape
from eclipsetiming.core import AU, BJD0, DAY, DERIVED, C, targets
from eclipsetiming.orbit import (
    PARAM,
    covariance,
    elements,
    gaia_days,
    kepler,
    orbit_table,
    projected,
    solve,
)
from eclipsetiming.photocentre import displacement
from eclipsetiming.spectra import btjd
from eclipsetiming.tess import centroid, fit_window, profile
from eclipsetiming.timing import trapezoid


def test_kepler_and_rank_checks():
    m = np.linspace(-60, 70, 900)
    for e in [0, 0.35, 0.89]:
        a = kepler(m, e)
        assert_allclose(a - e * np.sin(a), m, rtol=0, atol=5.0e-13)
    with pytest.raises(ValueError, match="Non-elliptical"):
        kepler(m, 1.0)
    with pytest.raises(ValueError, match="Insufficient"):
        solve(np.ones((4, 2)), np.arange(4))


def test_circular_line_of_sight():
    p = np.array([3.0, 3.0, 0.0, 90.0, 0.0, 365.25, 42.0])
    t = p[-1] + p[-2] * np.arange(5) / 4
    z, v = projected(t, p)
    assert_allclose(z, AU / C * np.array([0, 1, 0, -1, 0]), atol=2.0e-10)
    assert_allclose(v, 2 * np.pi * AU / (365.25 * DAY) * np.array([1, 0, -1, 0, 1]), atol=2.0e-10)
    p[3] = 0.0
    assert_allclose(projected(t, p), np.zeros((2, len(t))))


def test_radial_velocity_is_derivative_of_path_length():
    t = np.linspace(-4500, 4100, 64)
    params = np.stack([elements(o) for _, o in targets().iterrows()])
    dt = 0.001
    plus, _ = projected(t + dt, params)
    minus, _ = projected(t - dt, params)
    _, v = projected(t, params)
    assert_allclose((plus - minus) * C / (2 * dt * DAY), v, atol=4.0e-8)


def test_exact_gaia_reference_and_time_round_trip():
    origin = Time(2017.5, format="jyear", scale="tcb")
    assert abs(gaia_days(origin.tdb.jd - BJD0)) * DAY < 3.0e-5
    t = np.array([1000.0, 1800.0, 2200.0, 3600.0])
    assert_allclose(gaia_days(btjd(t)), t - 365.25 * 7.5, rtol=0, atol=5.0e-10)


def test_gaia_covariance_unpacking():
    catalog = orbit_table(DERIVED)
    for _, o in targets().iterrows():
        row = catalog.loc[o.source_id]
        cov = covariance(row)
        std = np.array([row[k + "_error"] for k in PARAM])
        assert_allclose(np.sqrt(np.diag(cov)), std)
        # Parameter 10 (period) with 11 (periastron) is last in the packed triangle.
        last = float(row.correlations[1:-1].split(",")[-1])
        assert cov[5, 6] / (std[5] * std[6]) == pytest.approx(last)
        assert np.linalg.eigvalsh(cov).min() > 0


def test_sky_plane_inversion_and_eclipse_shift():
    size, angle = 1.78, 0.65
    trial = np.r_[np.zeros(8), 0.0, size, size * np.cos(angle), 0.0]
    amplitude, inc, z = shape(trial)
    assert amplitude == pytest.approx(size)
    assert np.radians(inc) == pytest.approx(angle)
    assert_allclose(np.abs(z), [0.0, size * np.sin(angle)], atol=1.0e-10)
    light, pair, lost = 0.75, 1.6, 0.04
    after = (light - pair * lost) / (1 - lost)
    assert displacement(light, lost) * (1 - pair / light) == pytest.approx(after - light)


@pytest.mark.parametrize("cadence", [200, 600, 1800])
def test_recover_known_midpoint_depth_and_map(cadence):
    dt = cadence / (DAY * 1.31)
    phase = np.arange(-0.097, 0.099, dt)
    lag = -0.0059
    width = 0.016
    baseline = 1.003 - 0.03 * phase + 0.6 * phase**2
    # Numerical quadrature, independent of the analytic integrated Gaussian in the fitter.
    u = phase[:, None] + dt * np.linspace(-0.5, 0.5, 1001)
    shape = np.trapezoid(np.exp(-0.5 * ((u - lag) / width) ** 2), axis=1) / 1000
    y = baseline - 0.04 * shape
    mid, depth, _, weights = fit_window(phase, y, width, dt)
    assert abs(mid - lag) * 1.31 * DAY < 0.01
    assert depth == pytest.approx(0.04, abs=1.0e-7)
    counts = np.stack([y, baseline, baseline + 7 * y], axis=1)
    assert_allclose(weights @ counts, [0.04, 0, 0.28], atol=1.0e-6)
    assert_allclose(shape, profile(phase - lag, width, dt), atol=1.0e-7)


def test_trapezoid_integration_and_localization():
    x = np.linspace(-0.1, 0.1, 1001)
    y = trapezoid(x, 0.01, 0.038, 0.007)
    assert_allclose(y, y[::-1], atol=1.0e-13)
    assert np.trapezoid(y, x) == pytest.approx(0.058, abs=2.0e-7)
    image = np.zeros((13, 13))
    image[4, 7:9] = [3.0, 1.0]
    image[2, 1] = 2.0
    assert_allclose(centroid(image), [7.25, 4.0])
