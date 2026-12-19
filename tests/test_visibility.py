"""Exposure averaging, phase conventions and leakage between eclipse measurements."""

import numpy as np
import pytest

from eclipsetiming.tess import profile
from eclipsetiming.visibility import offset
from eclipsetiming.visibility_local import project
from eclipsetiming.visibility_profile import HALF, score, templates
from eclipsetiming.visibility_shape import NBIN, coefficients, contrast, membership


def test_membership_across_last_bin():
    q = np.array([-12.0, 7.0, 102.5 / NBIN, -0.5 / NBIN])
    w = membership(q, 0.8 / NBIN)
    assert np.allclose(w[:2, 0], 1)
    assert np.allclose(w[2, [6, 7]], 0.5)
    assert np.allclose(w[3, [-1, 0]], 0.5)
    assert np.allclose(membership(np.array([0.0]), 2 / NBIN)[0, [-1, 0, 1]], [0.25, 0.5, 0.25])
    assert np.allclose(offset(np.array([-0.2, 0.8, 2.8]), 0), -0.2)
    with pytest.raises(ValueError):
        membership(q, 0)


def test_response_and_quadrature_projection():
    n = 1400
    rng = np.random.default_rng(9321)
    x = rng.normal(size=(2, n, NBIN))
    x -= x.mean(axis=2, keepdims=True)
    true = np.zeros(NBIN)
    true[[-1, 0, 1]] = 0.17
    y = x[0] @ true
    m = np.column_stack([*x, y])
    coefficients0, opposite = coefficients(np.array([m.T @ m]), np.array([[0.0], [np.pi]]))
    assert np.allclose(coefficients0, true - true.mean())
    assert np.allclose(opposite, -coefficients0)
    assert np.argmax(contrast(coefficients0)) == 0
    assert contrast(coefficients0)[0] == pytest.approx(0.17)


def test_local_projection_removes_tilt_and_preserves_depth():
    q = np.linspace(-0.09, 0.09, 43)
    width = 0.0245
    dt = np.diff(q)[0]
    y = 1.2 + 2.0 * q - 1.7 * profile(q, width, dt)
    p = list(project(q, width, dt))
    assert len(p) == 2
    for j, cycle, _, ix, weight in p:
        assert j == cycle == 0
        assert weight @ y[ix] == pytest.approx(1.7)


@pytest.mark.parametrize("span", [0.0027, 0.0243])
def test_shape_integrals_and_derivatives(span):
    q = np.linspace(-0.075, 0.075, 105)
    profile, shift, width = templates(q, span).T
    a = q[:, None] + span * ((np.arange(2000) + 0.5) / 2000 - 0.5)
    assert np.allclose(profile, np.mean(np.maximum(0, 1 - (a / HALF) ** 2) ** 1.5, axis=1), atol=1e-7)
    eps = 1.0e-6
    s = (templates(q - eps * HALF, span) - templates(q + eps * HALF, span))[:, 0] / (2 * eps)
    b = (templates(q, span, HALF * (1 + eps)) - templates(q, span, HALF * (1 - eps)))[:, 0] / (2 * eps)
    assert np.allclose(shift, s, atol=1e-7)
    assert np.allclose(width, b, atol=1e-7)


def test_season_score_prefers_true_shape():
    rng = np.random.default_rng(22)
    a = rng.normal(size=(7, 48, 7))
    p = np.array([0.2, 0.0, 0.1])
    a[:, :, 6] = a[:, :, :3] @ p
    m = a.swapaxes(1, 2) @ a
    b, fold, gain = score(m, (0, 1, 2))
    assert np.allclose(b, p)
    assert np.allclose(fold, b)
    assert np.allclose(gain, m[:, 6, 6])
    assert score(m, (1,))[2].sum() < gain.sum()
