"""Independent linear-program checks on the historical clock bounds."""

import numpy as np
import pytest
from scipy.optimize import linprog

from eclipsetiming.core import DERIVED, RESULTS, table
from eclipsetiming.hi_constant import TIC, earliest_span, interval, minimum_tolerance
from eclipsetiming.hi_first import FIRST, series
from eclipsetiming.orbit import summaries


def test_allowed_slopes():
    assert interval([1, 2], [3, 7], [5, 10]) == (2, 7)
    a, b = interval([1, 1], [3, 7], [5, 10])
    assert a > b
    a, b = interval([0, 1, 2], [0, 1, 0], [0, 1, 0])
    assert a > b
    for slope in [-1.0, 1.0]:
        x = np.array([0.0, 1.0, 2.0])
        y = slope * x
        lo, hi = earliest_span(x, y, 0, np.array([-2.0, -3.0]))
        assert (lo, hi) == tuple(sorted([-2 * slope, -3 * slope]))
    with pytest.raises(ValueError):
        earliest_span(x, y, 0, np.array([2.0, 10.0]))


def test_period_bounds_versus_linear_programming():
    tess = summaries(table("events", DERIVED), TIC)
    n = tess.cycle.to_numpy()
    visit = table("sensitivity", DERIVED).query("tic==@TIC").set_index("sector").loc[tess.index]
    visit["nominal_s"] = tess.offset
    old = table("hi-first", RESULTS).set_index("visit")
    results = table("hi-constant", RESULTS)
    assert len(results) == 16
    for method, rows in results.groupby("hi_method"):
        ref = np.array([np.median(series(v, key=method).phases["reference"]) for v in FIRST])
        d = old[old.method == method].loc[list(FIRST)]
        a = np.column_stack((np.ones_like(n), n))
        b = np.column_stack((np.ones_like(ref), ref))
        for r in rows.itertuples():
            y = visit[r.tess_method].to_numpy()
            lo = 60 * (d.delay_min - r.range_factor * (d.delay_min - d.lo_min)).to_numpy()
            hi = 60 * (d.delay_min + r.range_factor * (d.hi_min - d.delay_min)).to_numpy()
            mat = np.vstack((a, -a, b, -b))
            tol = np.r_[-np.ones(2 * len(n)), np.zeros(2 * len(ref))]
            opt = linprog(
                [0, 0, 1],
                A_ub=np.column_stack([mat, tol]),
                b_ub=np.r_[y, -y, hi, -lo],
                bounds=[(None, None), (None, None), (0, None)],
            )
            assert opt.success
            direct = minimum_tolerance(n, y, ref, lo, hi)
            assert opt.fun == pytest.approx(direct[0], abs=1e-6)
            assert opt.fun == pytest.approx(r.min_tess_tolerance_s, abs=1e-6)
            assert opt.x[1] == pytest.approx(r.period_change_s, abs=1e-6)
            for j, sign in enumerate([1, -1]):
                values = []
                for row in b:
                    res = linprog(
                        row * sign,
                        A_ub=np.vstack([a, -a]),
                        b_ub=np.r_[y + 60, 60 - y],
                        bounds=(None, None),
                    )
                    assert res.success
                    values.append(res.fun)
                field = [r.earliest_for_60s_min, r.latest_for_60s_min][j]
                assert min(values) * sign / 60 == pytest.approx(field, abs=1e-6)
