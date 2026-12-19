"""Numerical checks for the additional colour and eclipse-shape tables."""

import numpy as np
import pytest
from numpy.testing import assert_allclose

from eclipsetiming.core import PRIMARY, RESULTS, table
from eclipsetiming.hi_chord import Disk, get, params, physical, secular
from eclipsetiming.hi_chord_data import XS, summarize
from eclipsetiming.hi_colours import LAWS, coefficients, factor, scale
from eclipsetiming.hi_depth import Visit
from eclipsetiming.hi_depth_inject import templates
from eclipsetiming.hi_depth_rebin import group
from eclipsetiming.hi_sed import WAVE
from eclipsetiming.hi_torque import anomaly, excursion


def test_averaging_never_crosses_a_gap():
    t = np.r_[np.arange(10.0), np.arange(15.0, 24.0)]
    v = Visit(1, 1, "synthetic", t, t / 3, 2 * t + 3, 1.0, 3.0, 0.01)
    b = group(v, 3, 1)
    assert_allclose(b.t, [2, 5, 8, 17, 20])
    assert_allclose(b.flux, 2 * b.t + 3)
    assert_allclose(b.phase, b.t / 3)
    assert b.dt == 3.0
    with pytest.raises(ValueError, match="Invalid grouping"):
        group(v, 3, 3)


def test_missing_light_preserved_by_exposure_averaging():
    model, _ = templates()[PRIMARY[0]][0]
    for step in [200, 600, 1800]:
        width = step / (1.312592 * 86400)
        for stretch in [0.8, 1.0, 1.17]:
            phases = (np.arange(-50, 51) + 0.21) * width
            loss = model.integrated(phases, width, shift=0.0009, stretch=stretch)
            assert_allclose(loss.sum() * width, model.area() * stretch, atol=1e-13)


@pytest.mark.parametrize("n", [1, 2, 4, 9])
def test_sparse_phase_nodes_preserve_mean(n):
    x = np.arange(n) * 0.001 + 0.003
    [r] = list(summarize(x, np.ones(n), np.array([0.0, 0.1])))
    assert r["n"] == n
    assert_allclose(np.mean([r[k] for k in XS]), np.mean(x))


def test_surface_flux_normalization_and_reddening():
    flux = np.array([2.0, 3.0, 6.0, 7.0])
    radius, rms, residual = scale(flux, flux / 4)
    assert_allclose([radius, rms], [2, 0], atol=1.0e-12)
    assert_allclose(residual, 0, atol=1.0e-12)
    assert_allclose(factor(10.0) / factor(5.0), 4.0)
    central = np.array([np.interp(550.0, WAVE, coefficients(law)) for law in LAWS])
    assert_allclose(central, central[0], atol=2.0e-5)


def test_shape_and_depth_limits_of_held_out_visits():
    s = table("hi-depth-change", RESULTS)
    q = s[(s.tic == PRIMARY[0]) & (s.source == "medium") & (s.baseline == "local") & (s.phase == 0)]
    widths = q[(q.range == "all") & (q.measure == "fwhm_min")].iloc[0]
    assert widths.difference * 60 == pytest.approx(75.22, abs=0.02)
    assert widths.min_omit > 0
    short = q[(q.range == "fast") & (q.measure == "depth")].iloc[0]
    assert short.min_omit < 0 < short.max_omit and short.wins == 1
    w = table("hi-wings-change", RESULTS)
    assert (w[(w.tic == PRIMARY[0]) & (w.center == "clock")].width_slope_s > 0).all()
    held = table("hi-chord-omissions", RESULTS)
    d = held[(held.phase == 0) & (held.tic == PRIMARY[0])]
    curves = d.pivot(index="sector", columns="variant", values="shape_ppm")
    assert len(curves) == 8
    assert (curves.angle < curves.scale).sum() == 7
    assert_allclose(np.sqrt((curves[["angle", "scale"]] ** 2).mean()), [264.58, 292.15], atol=0.01)


def test_chord_offsets_and_dilution():
    tic = PRIMARY[0]
    g = Disk(get(tic))
    d = table("hi-chord-models", RESULTS)
    r = d[(d.tic == tic) & (d.dilution == 0.24) & (d.variant == "angle")].iloc[0]
    p = params(r)
    assert_allclose(g.model(p, 0.24), 0.76 * g.model(p, 0.0, offset=g.time * p[4]), atol=1.0e-10)
    assert_allclose(g.model(p, 0.24, offset=0.0), g.model(np.r_[p[:4], 0.0, 0.0], 0.24))
    grid = table("hi-dilution", RESULTS)
    assert not grid.duplicated(["tic", "dilution"]).any()


@pytest.mark.parametrize("tic", PRIMARY)
def test_projected_torque_against_direct_angular_integration(tic):
    systems, stars = physical()
    row, o = systems.loc[tic], stars.loc[tic]
    i, j = np.deg2rad([79.0, o.inclination])
    d = 0.93
    # Start far from periastron. Cross the anomaly wrap and a full orbit.
    days = o.t_periastron + np.array([-0.63, 0.22, 0.37]) * o.period
    f = anomaly(o, days)
    assert_allclose(f[2] - f[0], 2 * np.pi)
    a = excursion(row, o, 79.0, [d], days)[0]
    assert_allclose((a[2] - a[0]) * 365.25 / o.period, secular(row, o, 79.0, d), atol=2e-12)

    # Independently project the vector torque of a circular ring.
    theta = np.linspace(f[0], f[1], 20001)
    u = theta + np.deg2rad(o.arg_periastron)
    rhat = np.column_stack([np.cos(u), np.sin(u) * np.cos(j), np.sin(u) * np.sin(j)])
    pole = np.array([np.sin(i) * np.sin(d), -np.sin(i) * np.cos(d), np.cos(i)])
    tangent = np.array([np.cos(i) * np.sin(d), -np.cos(i) * np.cos(d), -np.sin(i)])
    rate = (rhat @ pole) * (np.cross(rhat, pole) @ tangent) * (1 + o.eccentricity * np.cos(theta))
    coefficient = 1.5 * row.mass_fraction * row.period / o.period / (1 - o.eccentricity**2) ** 1.5
    expected = np.rad2deg(coefficient * np.trapezoid(rate, theta))
    assert_allclose(a[1] - a[0], expected, atol=3.0e-9)
