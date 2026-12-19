"""Geometry, finite integration, photometry and units of illustrative models."""

import numpy as np
import pandas as pd
import pytest

from eclipsetiming.core import DAY, RESULTS, table
from eclipsetiming.hi_conditional import GM, RSUN, binary
from eclipsetiming.hi_sed import attenuation, fit_radius, observed, weights
from eclipsetiming.hi_shape import binned, blocked, model


def test_opaque_disks():
    # Full cover, internal transit and no overlap, including a zero-width partial annulus.
    for u in (0.0, 0.73):
        np.testing.assert_allclose(blocked([0.0, 0.4, 2.5], 1.5, u), [1, 1, 0], atol=1e-12)
    assert blocked(0.0, 0.4, 0.0) == pytest.approx(0.16)
    assert blocked(1.45, 0.45, 0.55) == pytest.approx(0.0)
    # Analytic lens area for equal disks.
    d = np.linspace(0.03, 1.99, 147)
    lens = (2 * np.arccos(d / 2) - d * np.sqrt(4 - d * d) / 2) / np.pi
    np.testing.assert_allclose(blocked(d, 1.0, 0.0), lens, atol=5e-6)


def test_integrate_crossings_and_extra_light():
    p = (0.23, 0.35, 0.0, 0.17)
    period = DAY * 1.37
    times = np.array([0, 2300, -2300, period / 4])
    flux = model(times, 0, period, p, 0.0, 0.0)
    np.testing.assert_allclose(
        flux[0], 100 * 0.35**2 * np.array([1, 0.17]) / (1 + 0.35**2 * 0.17), atol=1e-4
    )
    np.testing.assert_allclose(flux[1], flux[2])
    np.testing.assert_allclose(flux[-1], 0)
    avg = model(times, 1800, period, p)
    np.testing.assert_allclose(avg[1], avg[2], atol=1e-10)
    fine = model(times[1] + np.linspace(-900, 900, 2001), 0, period, p)
    np.testing.assert_allclose(avg[1], fine.mean(axis=0), atol=0.003)
    np.testing.assert_allclose(model(times, 1800, period, p, dilute=0.25), 0.75 * avg)


def test_folding_absolute_time_keeps_eclipse_types_separate():
    d = pd.DataFrame(
        dict(
            sec=[-249, -40, 41, 248, 252, 446, 448] * 2,
            cycle=np.arange(14),
            phase=np.repeat([0, 0.5], 7),
            loss=np.repeat([3.1, 0.45], 7),
        )
    )
    bins = list(binned(d))
    assert [b["points"] for b in bins] == [4, 4]
    assert [b["loss"] for b in bins] == [3.1, 0.45]


def test_orbit_inverse_and_length_scale():
    period = 1.371459 * DAY
    k1, k2, i = 69.82, 147.5, 75.6
    o = binary(period, k1, k2, i)
    assert o["m1"] == pytest.approx(1.0894, abs=0.0002)
    assert k1 * o["m1"] == pytest.approx(k2 * o["m2"])
    assert 2 * np.pi * o["projected"] * RSUN / period == pytest.approx(k1 + k2)
    assert (2 * np.pi / period) ** 2 * (o["a"] * RSUN) ** 3 == pytest.approx(GM * (o["m1"] + o["m2"]))
    edge = binary(period, k1, k2, 90)
    assert o["m1"] * np.sin(np.deg2rad(i)) ** 3 == pytest.approx(edge["m1"])


def test_colour_scale_and_dust():
    assert attenuation(1000 / 1.82, 0.10) == pytest.approx(10 ** (-0.4 * 0.31))
    assert np.all(np.diff(attenuation([370, 470, 600, 850, 1300, 2150], 0.0243)) > 0)
    with pytest.raises(ValueError):
        attenuation(250, 0.02)
    assert len(observed()) == 15
    w = weights()
    assert set(observed()) <= set(w)
    for curve in w.values():
        assert np.min(curve) >= 0
        assert curve.sum() == pytest.approx(1)
    surf = table("hi-sed-surface", RESULTS)
    assert surf.bol_ratio.between(0.96, 1.0).all()
    flux = np.array([1e-15, 2e-15, 5e-16])
    r, s, diff = fit_radius(flux * 1.42**2 + 2e-16, flux, 2e-16)
    assert r == pytest.approx(1.42)
    assert s < 1e-10
    np.testing.assert_allclose(diff, 0, atol=1e-10)
    with pytest.raises(ValueError):
        fit_radius(flux, flux, 1e-15)


def test_two_radii_drawn_and_boundary_case():
    tab = table("hi-shape-models", RESULTS)
    main = tab.query(
        "visit=='S45' and baseline=='local' and u1==.55 and dilution==0 and size_input!=size_input"
    )
    a = main[main.ratio_input.isin([0.28, 0.55])].sort_values("k")
    assert len(a) == 2 and a.events.eq(31).all()
    assert a.inclination.iloc[0] > a.inclination.iloc[1]
    assert a.impact.iloc[0] < 1 < a.impact.iloc[1]
    assert np.ptp(a.rms_pct.to_numpy()) < 0.0001
    assert main.loc[main.ratio_input.isna(), "edge"].item()
