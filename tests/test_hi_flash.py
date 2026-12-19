"""Checks on the actual July images, simultaneous TESS controls and time reconstruction."""

import numpy as np
import pandas as pd
import pytest
from astropy.time import Time

from eclipsetiming.core import DAY, DERIVED, RESULTS, table, targets
from eclipsetiming.hi_fetch import TIC
from eclipsetiming.hi_flash import steps
from eclipsetiming.hi_flash_data import PEAK
from eclipsetiming.hi_flash_reductions import match, products
from eclipsetiming.hi_flash_screen import points, select
from eclipsetiming.hi_flash_tess import differentials, other_orbit, window
from eclipsetiming.hi_flash_tess_data import PEAKS
from eclipsetiming.hi_k2 import CADENCE, read
from eclipsetiming.hi_movers import params
from eclipsetiming.hi_viewer import time_utc


@pytest.mark.usefixtures("replay_data")
def test_real_july_event_and_photometry():
    d = read()
    k = np.flatnonzero(d["cadenceno"] == PEAK).item()
    v = np.arange(k - 1, k + 4)
    t = d["t"]
    period = targets().loc[TIC].inner_days
    flux = d["pixels"][:, d["mask"]].astype(float).sum(axis=1)
    usual = sum(np.interp(t[v] + delta, t, flux) for delta in (-period, period)) / 2
    diff = flux[v] / usual - 1
    assert k == 1534 and np.argmax(flux) == k
    assert np.allclose(100 * diff, [0.277, 6.057, 4.717, 2.310, 1.672], atol=0.001)
    x = table("hi-flash-flux", RESULTS)
    y = x[(x.series == "sap") & (x.method == "adjacent")].iloc[0]
    assert np.isclose(diff.sum() * CADENCE * DAY, y.equivalent_to_3_s, atol=0.002)
    assert np.isclose(y.excess, 56135, atol=0.1)
    assert x[x.series == "sap"].excess_pct.between(5.94, 6.26).all()
    camera = table("hi-flash-images", RESULTS)
    first = camera[camera.cadence == PEAK]
    assert len(first) == 156 and first.aperture.sum() == 81
    assert np.isclose(first[first.aperture].extra.sum(), y.excess, atol=0.1)
    assert np.allclose(first.observed - first.predicted, first.extra, atol=2e-5)
    assert 0.3 < first.extra.max() / y.excess < 0.36
    control = table("hi-flash-controls", RESULTS).query("sample=='bright'")
    assert len(control) == 16 and control.step_pct.notna().sum() == 15
    assert max(abs(control.single_step_pct)) < 0.21


def test_reject_gaps_and_repeated_epochs():
    v = np.array([0, 1, 2, 4, 5, 6, 7, 8])
    assert np.isnan(steps(v, v**2).loc[5])
    assert np.isnan(other_orbit(v, v**2, np.array([-1, 3, 9]), 0)).all()
    assert np.allclose(other_orbit(v, v**2, np.array([0.5, 1.5]), 0), [0.5, 2.5])
    with pytest.raises(ValueError, match="Exposure mismatch"):
        match(v, np.array([4.0, 4.0]))
    with pytest.raises(ValueError, match="Exposure mismatch"):
        match(v, np.array([3.1]))
    with pytest.raises(ValueError, match="Irregular"):
        match(v[::-1], v)


def test_screen_sign_and_counts():
    o = targets().loc[TIC]
    t = o.epoch_btjd + 0.22 * o.inner_days + np.arange(66) * 200 / DAY
    y = 100 + t - t[0]
    assert not points(o, "test", t, y, np.zeros(len(t)), 200 / DAY).bright.any()
    y[24:42] += 2
    p = points(o, "test", t, y, np.zeros(len(t)), 200 / DAY)
    _, ev = select(p)
    assert 1 in ev.sign.to_list()
    assert p[p["index"] == 24].first_pct.item() > 1.9
    hole = t.copy()
    hole[24:] += 0.01
    assert 24 not in points(o, "test", hole, y, np.zeros(len(t)), 200 / DAY)["index"].to_numpy()
    stats = table("hi-flash-search", RESULTS)
    assert tuple(stats[["steps", "bright_events", "dark_events"]].sum()) == (10611, 3, 8)
    trials = table("hi-flash-trials", RESULTS)
    assert np.array_equal((trials.first_pct >= 1) & (trials.second_pct >= 0.5), trials.bright)
    assert np.array_equal((trials.first_pct <= -1) & (trials.second_pct <= -0.5), trials.dark)


@pytest.mark.parametrize("dt", [200, 600])
def test_baseline_excludes_bright_samples(dt):
    steps, core, op = window(dt)
    assert np.all(op[:, core] == 0)
    for order in (1, 2):
        a = window(dt, order)[2]
        base = 100 + steps + 0.5 * steps**order
        counts = base + 22 * core
        assert np.allclose(a @ counts, base)
    assert sum(core) == (10 if dt == 200 else 4)


@pytest.mark.usefixtures("replay_data")
def test_no_overlap_and_timestamp_match():
    sample = table("hi-tess-controls", DERIVED)
    o = targets().loc[TIC]
    for k, peaks in PEAKS.items():
        data, _ = products(k)
        time = data.btjd.to_numpy()
        utc = time_utc(time, o, k)
        dt = round(DAY * np.median(np.diff(time)))
        steps, core, op = window(dt)
        for j in peaks:
            ix = differentials(o, time, j, peaks, steps, dt)
            assert np.unique(ix).size == ix.size
            assert np.all(abs(time[ix] - time[j]) > 0.2)
            other = sample[(sample.sector == k) & (sample.idx == j)]
            assert len(other) == 6 and other.frame.nunique() == 1
            assert abs(utc[j] - Time(other.utc.iloc[0], format="isot", scale="utc").unix) < 0.01
            assert np.all(other.nearest_arcsec > 45) and np.all(other.mag.between(9, 11.5))
            y = data.custom.to_numpy()[j + steps]
            line = np.polyfit(steps[np.any(op != 0, axis=0)], y[np.any(op != 0, axis=0)], 1)
            expected = np.polyval(line, steps)
            assert np.allclose(op @ y, expected)
            rise = np.mean(100 * (y / expected - 1)[core])
            assert rise > 0.5


def test_flagged_exposure_is_excluded():
    frames = table("hi-flash-tess-frames", RESULTS)
    curves = table("hi-flash-tess-reductions", RESULTS)
    d = frames[frames.idx == 3082]
    assert d[d.quality != 0].cadence.to_list() == [882516]
    assert d[d.quality == 512].relative.item() == 3
    rows = curves[(curves.idx == 3082) & (curves.selection == "unflagged")]
    assert len(rows) == 6 and np.all(rows.n == 9)
    assert rows.peak_pct.between(1.37, 1.65).all()
    assert rows.core_pct.min() > 1.0
    point = table("hi-flash-tess-pointing", RESULTS).query("source=='custom'")
    assert max(abs(point.change_pct)) < 0.02
    p = table("hi-flash-tess-pixels", RESULTS)
    exposed = p[(p["sample"] == "one") & (p.idx == 3082) & p.inside]
    assert np.isclose(exposed.measured.sum(), d[d.relative == 0].custom.item(), atol=0.01)
    assert np.isclose(exposed.excess.sum(), 260.77, atol=0.01)
    assert np.allclose(p.measured, p.expected + p.excess, atol=1e-6)


def test_solar_system_queries_used_the_right_times():
    k2 = table("hi-flash-clock", RESULTS).set_index("cadence")
    tess = table("hi-tess-controls", DERIVED)
    assert max(abs(k2.discrepancy_s)) < 0.02
    checks = pd.concat(
        [table(f"hi-moving{s}-check", DERIVED) for s in ["", "-extra"]], ignore_index=True
    )
    objects = pd.concat(
        [table(f"hi-moving{s}-objects", DERIVED) for s in ["", "-extra"]], ignore_index=True
    )
    assert len(checks) == 9 and checks.objects.sum() == len(objects)
    for r in checks.itertuples():
        if r.camera == "k2":
            expected = k2.loc[r.label].utc_approx
        else:
            g = tess[(tess.sector == int(r.camera[1:])) & (tess.idx == r.label)]
            expected = g.utc.iloc[0]
        assert expected == r.utc
        ts = Time(expected, format="isot", scale="utc")
        p = params(ts, r.camera)
        assert p["xobs-hel"] == checks.loc[r.Index, "xobs-hel"]
        near = objects[(objects.camera == r.camera) & (objects.label == r.label)]
        assert len(near) == r.objects and near.separation_as.min() > 60
