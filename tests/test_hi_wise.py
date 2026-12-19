"""Independent fits of the optical predictions to WISE visit photometry."""

import numpy as np
import pandas as pd
import pytest
from scipy.optimize import lsq_linear

from eclipsetiming.core import DAY, DERIVED, RESULTS, table, targets
from eclipsetiming.hi_wise_clocks import holdout, solution, template, visits
from eclipsetiming.hi_wise_test import choices, design, fit, shuffle


@pytest.fixture(scope="module")
def phot():
    return table("hi-wise", DERIVED)


def test_survey_masks(phot):
    assert not phot.duplicated(["tic", "survey", "exposure", "band"]).any()
    assert phot.separation_as.between(0, 2).all()
    assert set(phot.loc[phot.unsaturated, "survey"]) == {"NEOWISE"}
    assert not (phot.unsaturated & ~phot.standard).any()
    assert not (phot.standard & ~phot.relaxed).any()
    assert (phot.saturation[phot.unsaturated] == 0).all()
    assert np.max(abs(phot.btjd - (phot.mjd - 56999.5)) * DAY) < 600
    for _, group in phot.groupby("tic"):
        s = visits(group, "strict")
        assert (s.nb == 1).all() and (s.fit_chi < 3).all()
        assert all(s.groupby(["visit", "band"]).size() >= 5)


def test_zero_shift_matches_joint_weighted_fit(phot):
    null = table("hi-wise-null", RESULTS)
    for tic, o in targets().iterrows():
        best, clocks = choices(o)
        clock = clocks[best]
        s = visits(phot[phot.tic == tic], "standard")
        scores = []
        for _, d in s.groupby("band"):
            q = clock.phase(o, d.btjd.to_numpy())
            np.testing.assert_allclose(template(clock, q, 1), clock.pulse(q), atol=1e-10)
            fitted, pieces, config = fit(d, clock, q, q, False)
            # Include every visit offset, both dips and both harmonics in one linear fit.
            x = design(d.btjd.to_numpy(), d.visit.to_numpy(), q, False)
            full = np.column_stack((x, clock.pulse(q - 0.5), clock.pulse(q)))
            flux = 10 ** (-0.4 * (d.magnitude.to_numpy() - np.median(d.magnitude)))
            w = 1 / (0.4 * np.log(10) * d.mag_error.to_numpy())
            b = np.linalg.lstsq(w[:, None] * full, (1 - flux) * w, rcond=1e-10)[0]
            assert b[-1] * 100 == pytest.approx(fitted["depth_pct"], abs=1e-9)
            assert b[-2] * 100 == pytest.approx(fitted["shallow_pct"], abs=1e-9)
            assert pieces.contrib.sum() == pytest.approx(0, abs=1e-7)
            score = shuffle(config, np.zeros((1, 1 + int(s.visit.max()))))[0]
            assert score == pytest.approx(fitted["coefficient"], abs=1e-9)
            scores.append(score)
        joint = null[(null.tic == tic) & (null.band == "pair")].score.item()
        assert joint == pytest.approx(sum(scores) / np.sqrt(2), abs=1e-9)


@pytest.mark.parametrize("trend", [False, True])
def test_train_on_other_visits(phot, trend):
    tic = 289095474
    o = targets().loc[tic]
    best, clocks = choices(o)
    d = visits(phot[phot.tic == tic], "standard").query("band=='w2'")
    j = d.visit.min()
    train = d.visit != j
    t = d.btjd.to_numpy()
    q = clocks[best].phase(o, t)
    w = 1 / (0.4 * np.log(10) * d.mag_error.to_numpy())
    y = 1 - 10 ** (-0.4 * (d.magnitude.to_numpy() - d.magnitude.median()))
    harmonics = design(t[train], d.visit.to_numpy()[train], q[train], trend)
    x = np.column_stack([harmonics, clocks[best].pulse(q[train]), clocks[best].pulse(q[train] - 0.5)])
    bounds = np.full(x.shape[1], -np.inf)
    bounds[-2:] = 0
    coeff = lsq_linear(x * w[train, None], y[train] * w[train], bounds=(bounds, np.inf)).x
    records, _ = holdout(o, d, "trend" if trend else "standard", clocks, best)
    row = records[(records.visit == j) & (records.clock == best)].iloc[0]
    assert 100 * coeff[-2] == pytest.approx(row.primary_pct, abs=2e-8)
    assert 100 * coeff[-1] == pytest.approx(row.shallow_pct, abs=2e-8)
    h = design(t[~train], d.visit.to_numpy()[~train], q[~train], trend)
    xx = np.column_stack((h[:, -4:], clocks[best].pulse(q[~train]), clocks[best].pulse(q[~train] - 0.5)))
    z = (y[~train] - xx @ coeff[-6:]) * w[~train]
    baseline = h[:, :-4] * w[~train, None]
    resid = z - baseline @ np.linalg.lstsq(baseline, z, rcond=None)[0]
    assert resid @ resid == pytest.approx(row.loss, abs=1e-8)


def test_fit_respects_nonnegative_eclipses():
    rng = np.random.default_rng(368)
    x = rng.normal(size=(60, 6))
    b = np.array([1, 2, 3, 4, 0.03, -0.009])
    y = x @ b
    solved = solution(x, y)
    ref = lsq_linear(x, y, bounds=(np.r_[np.full(4, -np.inf), 0, 0], np.inf))
    np.testing.assert_allclose(solved, ref.x, atol=1e-8)
    assert solved[-1] == 0


def test_two_bands_in_one_block():
    d = table("hi-wise-held", RESULTS)
    for r in table("hi-wise-scores", RESULTS).query("band=='pair'").itertuples():
        g = d[(d.tic == r.tic) & (d.selection == r.selection)]
        z = pd.pivot_table(g, index="visit", columns="clock", values="loss", aggfunc="sum")
        gap = z[r.alternative] - z[r.chosen]
        assert gap.sum() == pytest.approx(r.gain, abs=1e-7)
        assert (gap.sum() - gap.max()) == pytest.approx(r.min_omit, abs=1e-7)
        assert r.visits == len(gap)
