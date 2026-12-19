"""Conditional physics and bookkeeping checks for short-period signatures."""

from types import SimpleNamespace

import numpy as np
import pandas as pd
import pytest
from numpy.testing import assert_allclose

from eclipsetiming.core import PRIMARY, RESULTS, table, targets
from eclipsetiming.inner_delay import delay_seconds, midpoint
from eclipsetiming.inner_motion import gain, nested, operator
from eclipsetiming.inner_scale import geometry
from eclipsetiming.physical import mass_function


@pytest.mark.parametrize("sign", [-1, 1])
def test_mass_centre_and_light_centre(sign):
    o = targets().loc[PRIMARY[0]]
    s = SimpleNamespace(A=sign * 2.6, B=-sign * 4.3, K=54, period=1.31)
    g = geometry(o, s)
    assert g["possible"]
    for label, choice in [("plus", 1), ("minus", -1)]:
        beta = g["light_" + label]
        assert beta * s.B + (1 - beta) * s.A == pytest.approx(choice)
        assert 0 < beta < 1
    assert g["pair_mass"] * s.A + g["outer_mass"] * s.B == pytest.approx(0, abs=1e-10)
    assert g["fast_mass"] * s.K == pytest.approx(g["secondary_mass"] * g["K2_kms"])
    assert mass_function(g["inner_au"], s.period) == pytest.approx(g["pair_mass"])
    assert mass_function(g["fast_au"], s.period) == pytest.approx(
        g["secondary_mass"] ** 3 / g["pair_mass"] ** 2
    )


@pytest.mark.parametrize("a,b", [(0, 1), (2, 3), (-1, -1), (-0.5, 0.8)])
def test_impossible_spectral_interpretation(a, b):
    p = SimpleNamespace(A=a, B=b, K=10, period=1.31)
    assert not geometry(targets().loc[PRIMARY[0]], p)["possible"]


def test_displacement_recovered_from_simulated_scans():
    rng = np.random.default_rng(29639)
    x = rng.normal(size=(80, 9))
    z = rng.normal(size=(80, 2))
    u = np.array([15.0, -7.2])
    y = x @ np.arange(9) + z @ u
    groups = np.arange(80) // 16
    simple, err, coef = nested(x, z, y, groups)
    assert_allclose(coef, u, atol=1e-11)
    assert gain(simple, err) == pytest.approx(100)
    assert_allclose(err, 0, atol=1e-9)
    check = operator(x, groups)
    for k in np.unique(groups):
        test = groups == k
        assert_allclose(check[np.ix_(test, test)], np.eye(test.sum()))
        pred = x[test] @ np.linalg.lstsq(x[~test], y[~test], rcond=None)[0]
        assert_allclose(simple[test], y[test] - pred, atol=1e-9)


def test_linear_drift_cancels_and_missing_cycles_stay_missing():
    n = np.arange(20) / 2
    s = delay_seconds(1.32, 50, 180)
    assert s > 0 and delay_seconds(1.32, 180, 50) == -s
    d = pd.DataFrame(dict(cycle=n, sector=1, boundary=False, offset_s=45 + n * 22 + s * (n % 1 != 0)))
    d.loc[4, "boundary"] = True
    d.loc[14:, "sector"] = 2
    z = midpoint(d.drop(index=8))
    assert len(z) == 10 and z.middle.nunique() == 2
    assert_allclose(z.delta_s, s)
    assert not set(z.cycle).intersection([1.5, 2, 2.5, 3.5, 4, 4.5, 6.5, 7])
    with pytest.raises(ValueError, match="per integer"):
        midpoint(pd.concat([d, d]))


def test_raw_gap_and_synthetic_controls():
    combined = table("inner-lag-triplets", RESULTS)
    assert combined.wide_s.abs().max() < 0.1
    primary = combined[(combined.series == "aperture") & (combined.middle == "shallow")]
    s = table("inner-lag", RESULTS)
    for tic in PRIMARY:
        ref = primary[primary.tic == tic].groupby("sector").delta_s.median()
        evidence = s[(s.tic == tic) & (s.middle == "shallow")].set_index("series")
        assert ref.median() == pytest.approx(evidence.loc["aperture", "median_s"])
        for model in ("synthetic_0", "synthetic_1"):
            r = evidence.loc[model]
            assert abs(r.median_s - r.expected_s) < 0.3
