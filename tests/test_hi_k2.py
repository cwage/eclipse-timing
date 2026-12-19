"""Check absolute epochs, fixed predictions and actual flux against other computations."""

from hashlib import sha256

import numpy as np
import pytest
from scipy.integrate import quad

from eclipsetiming.core import BJD0, DAY, DERIVED, RESULTS, table, targets
from eclipsetiming.hi_fetch import TIC
from eclipsetiming.hi_k2 import CADENCE, FIRST, LAST, ZERO, read
from eclipsetiming.hi_k2_test import tent
from eclipsetiming.hi_leverage import contrast, nominal
from eclipsetiming.hi_transfer import schedules
from eclipsetiming.orbit import design


def test_forecasts_unchanged():
    expected = {
        "k2-predictions": "5d808f342e16e9e789a048c0660b95b719bdad4c4650b2071f239bfcbb8697d4",
        "transfer-models": "a5431b8af9103b7d9edd95093425777af04f54fe0d8a20954b0dd7d4cd36982f",
        "transfer-expected": "2ea1521faf9c9ebaba4fca708dec73e1734c6e85f79f8cf219cecea35181960e",
    }
    for name, digest in expected.items():
        assert sha256((RESULTS / f"hi-{name}.csv").read_bytes()).hexdigest() == digest
    forecasts = table("hi-k2-predictions", RESULTS)
    assert forecasts.pivot(index="cycle", columns="model", values="offset_s").shape == (58, 15)
    o = targets().loc[TIC]
    raw = forecasts.cycle * o.inner_days + o.epoch_btjd
    assert np.max(abs((forecasts.btjd - raw) * DAY - forecasts.offset_s)) < 0.0001
    assert (raw + BJD0 - ZERO).between(FIRST, LAST).all()


@pytest.mark.usefixtures("replay_data")
def test_mask_and_cadence():
    data = read()
    assert data["mask"].shape == data["allpix"].shape == (13, 13)
    assert data["mask"].sum() == 81 and data["allpix"].sum() == 156
    assert not np.any(data["mask"] & ~data["allpix"])
    assert np.all(np.diff(data["cadenceno"]) > 0)
    span = np.diff(data["t"]) / np.diff(data["cadenceno"])
    assert abs(span / CADENCE - 1).max() < 0.0002
    assert data["t"][0] > FIRST + (ZERO - BJD0)
    assert data["t"][-1] < LAST + (ZERO - BJD0)
    assert len(data["t"]) == 3502
    counts = data["pixels"].astype(float)[:, data["mask"]].sum(1)
    assert np.abs(counts - data["flux"]).max() < 0.1


def test_tent_cadence():
    dt = DAY * CADENCE
    w = 71.0 * 60
    grid = np.linspace(-6200.0, 6200.0, 40)
    ref = [
        quad(lambda s: max(0.0, 1.0 - abs(s) / w), t - dt / 2, t + dt / 2, points=[-w, 0, w])[0] / dt
        for t in grid
    ]
    assert np.allclose(tent(grid, dt), ref, atol=1e-11)
    assert np.allclose(tent(grid, dt), tent(-grid, dt))


@pytest.mark.usefixtures("replay_data")
def test_independent_k2_prediction_test():
    """Fit all brightness terms at once with numerical integration of each exposure."""
    o = targets().loc[TIC]
    data = read()
    times = data["t"]
    f = data["flux"] / np.median(data["flux"]) - 1
    s = table("hi-k2-scores", RESULTS)
    z, w = np.polynomial.legendre.leggauss(16)
    test = s[s.model.isin(["linear", "pipeline", "minus", "plus"])]
    assert len(test) == 4 * 56
    for r in test.itertuples():
        phase = (times - o.epoch_btjd) / o.inner_days - r.cycle
        ix = abs(phase) < 0.1
        assert ix.sum() == r.exposures
        u = phase[ix] / 0.1
        xx = phase[ix, None] + (0.5 * z[None, :] * CADENCE - r.prediction_s / DAY) / o.inner_days
        pulse = np.exp(-0.5 * (xx / o.sigma_phase) ** 2) @ (w / 2)
        x = np.column_stack([np.ones(len(u)), u, u * u])
        mat = np.column_stack([x, -pulse])
        b = np.linalg.lstsq(mat, f[ix], rcond=None)[0]
        for dip, ref in [(max(0.0, b[-1]), r.free_sse), (0.035, r.fixed_sse)]:
            y = f[ix] + dip * pulse
            residual = y - x @ np.linalg.lstsq(x, y, rcond=None)[0]
            assert residual @ residual == pytest.approx(ref, rel=1e-8, abs=1e-14)
    centered = s.pivot(index="cycle", columns="model", values="residual_s").abs()
    assert (centered.pipeline < centered.linear).sum() == 45
    assert s[s.model == "pipeline"].exposures.sum() == 661


def test_three_dates_cancel_ephemeris():
    n, y = nominal()
    a = contrast(n)
    assert a.sum() == pytest.approx(0.0, abs=1e-15)
    assert a @ n == pytest.approx(0.0, abs=1e-12)
    assert a @ y == pytest.approx(-122.35049, abs=1e-4)
    assert (y[1] - np.interp(n[1], n[::2], y[::2])) == pytest.approx(a @ y)
    assert a @ (y + 50 - 7 * n) == pytest.approx(a @ y)
    for bad in [[1, 1, 3], [2, 3, 1], [1, 2]]:
        with pytest.raises(ValueError):
            contrast(bad)
    o = targets().loc[TIC]
    x = design(o, n)
    for name, s in schedules(o).items():
        point = s.delay(n, x[:, 2])
        if name in ("quadratic", "photometry"):
            assert np.allclose(point, y, atol=1e-6)
        elif name == "velocity":
            assert a @ point == pytest.approx(-132.62949, abs=1e-4)
        elif name == "constant":
            assert a @ point == pytest.approx(0.0, abs=1e-10)


def test_bias_and_position_controls():
    bias = table("hi-k2-bias", RESULTS)
    matched = bias[(bias.profile == "matched") & (bias.method == "flat")]
    assert len(matched) == 2 and matched.max_abs_s.max() < 0.001
    loc = table("hi-k2-position", RESULTS)
    main = loc[(loc.phase == 0) & (loc.subset == "all") & (loc.degree == 4)]
    assert len(main) == 2 and main.displacement_pix.max() < 0.05
    test = table("hi-k2-controls", RESULTS)
    depth = test.groupby("phase").depth_pct.median()
    assert max(abs(depth[0.25]), abs(depth[0.75])) < 0.04
    assert depth[0] > 2.9 and 0.25 < depth[0.5] < 0.6


def test_spectroscopic_crosscheck():
    obs = table("hi-lamost", DERIVED).iloc[0]
    assert obs.source_id == targets().loc[TIC].source_id
    assert obs["mask"] == 64
    assert obs.epic == 248817572 and obs.rv == 95.54
    vel = table("hi-lamost-test", RESULTS)
    assert vel[vel.model.isin(["linear", "pipeline"])].residual_kms.abs().max() < obs.rv_error
    lines = table("hi-lamost-absorption", RESULTS)
    assert lines[lines.lines == "1+2+3"].centre_kms.between(89, 95).all()
