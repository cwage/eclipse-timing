"""Check the validation partition, whole-visit comparisons and half-cycle test."""

from dataclasses import replace
from hashlib import sha256

import numpy as np
import pytest

from eclipsetiming.core import RESULTS, table
from eclipsetiming.hi_clock import SCIENCE, dip
from eclipsetiming.hi_compare import combine
from eclipsetiming.hi_epochs import RANGES, select, signs
from eclipsetiming.hi_first import series
from eclipsetiming.hi_secondary import INDEX, PHASES, profile


def test_unseen_forecasts_and_b_visits():
    digests = {
        "models": "a5431b8af9103b7d9edd95093425777af04f54fe0d8a20954b0dd7d4cd36982f",
        "expected": "2ea1521faf9c9ebaba4fca708dec73e1734c6e85f79f8cf219cecea35181960e",
    }
    for label, expected in digests.items():
        assert sha256((RESULTS / f"hi-transfer-{label}.csv").read_bytes()).hexdigest() == expected
    t = table("hi-transfer-visits", RESULTS).query("side=='b'")
    assert t.visit.nunique() == 7
    assert t.groupby(["method", "model"]).visit.nunique().eq(7).all()
    assert len(t) == 56 and "B14" in set(t.visit)
    r = table("hi-transfer-contrasts", RESULTS)
    for method, count, extreme in [("flux", 6, 10), ("aperture", 4, 26)]:
        d = r[
            (r.method == method)
            & (r.criterion == "fixed_gain")
            & (r.model == "velocity")
            & (r.other == "constant")
        ].iloc[0]
        assert d.better == count and d.extreme == extreme and d.assignments == 128
        assert d.min_omit > 0


def test_difference_signs():
    d = np.array([1.0, 2.0, 4.0])
    z = signs(d)
    assert z["fraction"] == 0.25 and z["min_omit"] == 3 and z["max_omit"] == 6
    assert signs(-d)["extreme"] == z["extreme"]
    assert signs(np.zeros(7))["fraction"] == 1
    with pytest.raises(ValueError):
        signs(np.array([1.0, np.nan]))


def test_full_coverage_and_counts():
    d = table("hi-coverage", RESULTS)
    assert d.files.sum() == 15976
    assert d.measured.sum() == 14984
    assert d.loc[d.measured == 0, "visit"].tolist() == ["A23"]
    use = dict(select(d))
    names = [v for a, b in RANGES for v in use[f"{a}-{b}"].visit]
    assert len(set(names)) == len(names) == 25
    assert "A08" not in names and "B14" in names
    assert set(names) == set(use["validation"].visit) | set(use["later"].visit)
    assert len(use["validation"]) == 14 and use["validation"].measured.sum() == 7931
    c = table("hi-epochs", RESULTS)
    assert c.query("method=='flux' and visit=='validation'").cycles.item() == 161
    assert c.query("method=='flux' and visit=='later'").cycles.item() == 134
    assert (c.query("visit=='2007-2010'").min_omit >= 31.5).all()
    assert (c.query("visit=='2024-2026'").max_omit < 0).all()


def test_visit_randomization_preserves_shared_clock_offsets():
    rng = np.random.default_rng(401)
    g = rng.uniform(0.2, 4.3, size=(4, 6, 2, 9))
    shifts = rng.integers(9, size=(30, 4))
    checks = []
    for h in shifts:
        chosen = np.array([g[i, :, :, j] for i, j in enumerate(h)])
        vals = chosen.sum(axis=0)
        checks.append(vals[:, 0] / np.sqrt(vals[:, 1]))
    np.testing.assert_allclose(combine(g, shifts), checks)
    with pytest.raises(ValueError):
        combine(g, shifts + 9)
    out = table("hi-null", RESULTS).query("clock=='wide'")
    a = out[out["sample"].isin(["validation", "validation_A", "validation_B"])]
    assert len(a) == 6 and a.any_clock.eq(0).all() and a.draws.eq(100000).all()


@pytest.mark.parametrize("visit", ["A08", "B14"])
def test_half_cycle_projection_independent_of_primary(visit):
    c = series(visit, key="flux")
    phase = c.phases["wide"]
    assert PHASES[INDEX] == 0.5
    a = c.residual(dip(phase, c.o) / c.sigma)
    b = c.residual(dip(phase - 0.5, c.o) / c.sigma)
    assert np.linalg.norm(a) > 1 and np.linalg.norm(b) > 1
    for first in (0.0, 0.02, 0.18):
        mock = replace(c, clean=first * a + 0.0054 * b)
        x, y = profile(mock)[:, INDEX]
        assert x / y == pytest.approx(0.0054, abs=1e-12)
    expected = np.linalg.lstsq(np.column_stack([a, b]), c.clean, rcond=None)[0]
    value = profile(c)[:, INDEX]
    assert value[0] / value[1] == pytest.approx(expected[1], abs=1e-12)
    vals = table("hi-secondary-visits", RESULTS)
    selected = vals[(vals.star == SCIENCE) & (vals.method == "flux") & (vals.visit == visit)]
    assert selected.depth_pct.item() == pytest.approx(100 * expected[1])
