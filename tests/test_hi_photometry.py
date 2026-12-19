"""Checks on HI-1 registration, timing, sky subtraction, injection and phase tests."""

import numpy as np
import pytest

from eclipsetiming.core import DAY, DERIVED, RESULTS, table, targets
from eclipsetiming.hi_batch import dates, windows
from eclipsetiming.hi_clock import CLOCKS, DEPTH, TIC, controls, dip
from eclipsetiming.hi_compare import combine, null, score
from eclipsetiming.hi_first import series
from eclipsetiming.hi_inject import INJECT, LOCATIONS, halo, recover
from eclipsetiming.hi_patches import sky_patches
from eclipsetiming.hi_stars import quality


def test_crossings():
    plan = list(windows())
    assert len(plan) == 27
    assert len(set(r.visit for r in plan)) == 27
    samples = [(r.side, d) for r in plan for d in dates(r)]
    assert len(set(samples)) == len(samples)
    assert [r.visit for r in plan if r.role == "development"] == ["A08"]
    assert len([r for r in plan if r.role == "validation"]) == 14
    assert dates(next(windows(["B11"])))[-1] == "20120108"
    with pytest.raises(ValueError):
        list(windows(["B12"]))


def test_reject_weak_registration():
    h = {"N_IMAGES": 30, "NMISSING": 0}
    p = dict(dxx=0.0, dyy=0.0, dxy=0.0, dyx=0.0, anchors=12, rms_pix=0.299)
    assert quality(h, p) == "ok"
    for delta in [{"anchors": 11.0}, {"dxx": -0.03}, {"dxy": 0.2, "dyx": -0.2}, {"rms_pix": 0.3}]:
        assert quality(h, p | delta) == "weak astrometry"
    assert quality(h | {"N_IMAGES": 29}, p) == quality(h | {"NMISSING": 1}, p) == "flags"


@pytest.mark.parametrize("visit", ["A08", "B08"])
def test_exposure_midpoints_and_barycentric_sign(visit):
    d = table("hi-" + visit + "-times", DERIVED).query("status == 'ok'")
    assert len(d) > 500 and d.midpoint_error_s.abs().max() < 0.002
    assert (d.header_delay - d.jpl_delay).abs().max() < 0.1
    assert d.jpl_delay.max() < -350
    assert np.all(np.diff(d.btjd) > 0)


def test_temporal_median_in_same_detector_coordinates():
    # Detector pixel (11, 8) moves in a field cutout whose origin changes.
    n = 39
    times = np.arange(n) / 36
    origin = np.column_stack([np.arange(n) % 5, np.zeros(n, dtype=int)])
    y, x = np.indices((16, 17))
    images = (x[None] + origin[:, 0, None, None] + 40 * y[None]).astype(float)
    mid = n // 2
    images[mid - 2 : mid + 3] += 123
    good = np.ones(n, dtype=bool)
    good[4] = False
    centres = np.tile([11, 8], (n, 1, 1))
    value, sky, count = sky_patches(images, origin, centres, good, times)
    np.testing.assert_allclose(value[mid] - sky[mid], 123)
    assert sky[mid, 0, 4, 4] == 331
    assert count[mid, 0, 4, 4] == n - 6
    assert np.isnan(value[4]).all()
    good[8:] = False
    assert np.isnan(sky_patches(images, origin, centres, good, times)[1]).all()


def test_gaussian_integration_around_phase_wrap():
    o = targets().loc[TIC]
    q = np.array([-3173, -1.012, -0.01, 0, 0.02, 0.08, 0.5, 1.00001, 1175.025])
    dt = ((np.arange(10000) + 0.5) / 10000 - 0.5) * 1800 / (DAY * o.inner_days)
    x = (q - np.rint(q))[:, None] + dt
    exact = np.exp(-0.5 * (x / o.sigma_phase) ** 2).mean(axis=1)
    np.testing.assert_allclose(dip(q, o), exact, atol=2e-10)


@pytest.mark.parametrize("visit", ["A08", "B08"])
def test_injected_depth_and_full_weighted_solution(visit):
    c = series(visit)
    q = c.phases["reference"]
    trial = dip(q[:, None] - LOCATIONS, c.o) @ INJECT
    np.testing.assert_allclose(recover(c, trial), INJECT, atol=1e-10)
    g = c.data
    assert not g.listed.any()
    y = (
        1 - g.flux.to_numpy() / np.nanmedian(table(f"hi-{visit}-flux", RESULTS).query("star==41").flux)
    ) / c.sigma
    mat = controls(g.btjd.to_numpy(), g.x.to_numpy(), g.y.to_numpy(), c.o) / c.sigma[:, None]
    template = dip(c.phases["wide"], c.o) / c.sigma
    full = np.column_stack((mat, template))
    fit = np.linalg.lstsq(full, y, rcond=1e-9)[0]

    def loss(v):
        res = v - mat @ np.linalg.lstsq(mat, v, rcond=1e-9)[0]
        return res @ res

    a, b = c.evaluate(c.phases["wide"], [0])[:, 0]
    assert a / b == pytest.approx(fit[-1], abs=1e-10)
    assert loss(y) - loss(y - DEPTH * template) == pytest.approx(score(a, b)["fixed_gain"], abs=1e-8)


def test_injected_halo_conserves_flux():
    y, x = np.mgrid[-15:16, -15:16]
    for u, v in [(-0.3, 0.06), (0.5, 0.48), (0, 0)]:
        h = halo(x - u, y - v)
        assert h.min() >= 0
        assert h.sum() == pytest.approx(1.0, abs=1e-12)


def test_randomization_carries_all_models_together():
    grid = np.random.default_rng(397).normal(size=(3, len(CLOCKS), 2, 7))
    grid[:, :, 1, :] = grid[:, :, 1, :] ** 2 + 0.03
    shifts = np.array([[6, 5, 3], [0, 0, 0], [1, 5, 4]])
    direct = []
    for row in shifts:
        a, b = np.sum([grid[j, :, :, k].T for j, k in enumerate(row)], axis=0)
        direct.append(a / np.sqrt(b))
    np.testing.assert_allclose(combine(grid, shifts), np.stack(direct))
    with pytest.raises(ValueError):
        combine(grid, shifts + 1)
    for i, r in enumerate(null(grid, 201, 20)):
        assert r["coefficient"] == pytest.approx(direct[1][i])
        assert 0 < r["p_same"] <= r["p_six"] <= 1
