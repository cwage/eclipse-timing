"""Check independent velocity fits, source joins, simulations and calibrations."""

from dataclasses import replace

import numpy as np
import pytest
from scipy.optimize import nnls

from eclipsetiming.core import DERIVED, PRIMARY, RESULTS, table, targets
from eclipsetiming.hi_doubles import parameters
from eclipsetiming.hi_kovalev import locked
from eclipsetiming.hi_rave import predicted, read, vacuum
from eclipsetiming.hi_rave_control import transfer
from eclipsetiming.hi_rave_plan import TIC, config
from eclipsetiming.hi_rave_velocity import pair_scores
from eclipsetiming.hi_slow import positive, setup
from eclipsetiming.hi_slow_dates import Library, clusters, fit_gain, shuffled
from eclipsetiming.hi_slow_iron import CENTRES, REST, probe
from eclipsetiming.hi_slow_period import fast_track, shape, unit
from eclipsetiming.hi_slow_visits import evidence
from eclipsetiming.rave import OBSERVATION
from eclipsetiming.spectra import Spectra


@pytest.mark.usefixtures("replay_data")
def test_independent_doppler_sign():
    s, fast = fast_track(setup(TIC, source="calcium"), "none")
    injected = np.linspace(-80, 88, len(s.t))
    depth = 0.17 * s.sampled(1, injected, gamma=0.0)
    q = replace(s, data=replace(s.data, depth=depth))
    r = evidence(q, injected, fast)
    assert np.allclose(injected[r.argmax(axis=1)], injected)
    wave = np.linspace(868.87, 869.38, 51)
    use, h, n = probe(wave, CENTRES)
    from eclipsetiming.core import C

    z = np.exp(-0.5 * ((C * np.log(wave[use] / REST) - 36.5) / 14) ** 2)
    i = (h @ z).argmax()
    assert CENTRES[i] == 36.5
    assert h[i] @ z == pytest.approx(n[i])


@pytest.mark.usefixtures("replay_data")
def test_vectorized_track_matches_slow_code():
    for tic in PRIMARY:
        s = setup(tic, source="calcium")
        v = s.slow * s.B
        bank = Library(s, v)
        rng = np.random.default_rng(99)
        order = shuffled(s.t, rng, 7)
        night = clusters(s.t)
        assert np.all(np.sort(order, axis=1) == np.arange(len(s.t))[None])
        for k in np.unique(night):
            assert (np.ptp(night[order[:, night == k]], axis=1) == 0).all()
        a = s.mapped(0, s.fast)
        y = s.data.project(s.data.depth)
        _, _, base = positive(y, a, a * 0.0)
        for index, loss in zip(order, bank.gain(order), strict=True):
            b = s.mapped(1, v[index])
            amp, err = nnls(np.column_stack([a.ravel(), b.ravel()]), y.ravel())
            assert np.min(amp) >= 0
            assert loss == pytest.approx(np.sum(y * y) - err**2 - base, abs=1e-7)
        assert bank.gain(np.zeros((1, len(s.t)), int))[0] == pytest.approx(0.0, abs=1.0e-9)


@pytest.mark.usefixtures("replay_data")
def test_velocity_grid_and_eccentric_elements():
    for tic in PRIMARY:
        s = setup(tic, source="calcium")
        o = targets().loc[tic]
        t, phi, (e, w, k) = shape(o, s)
        assert np.allclose(k * unit(t / o.period + phi, e, w), s.slow * s.B)
        bank = Library(s, np.arange(-32.0, 33.0, 1.0), fast=False)
        v = np.round(s.slow * s.B)
        d = s.mapped(1, v)
        fit = positive(s.data.project(s.data.depth), d * 0, d)[2]
        assert bank.nearest(v[None])[0] == pytest.approx(fit)


def test_candidate_is_exact_observation():
    r = table("hi-kovalev", DERIVED)
    assert len(r) == 1 and r.obs_id.item() == OBSERVATION and bool(r.sb2.item())
    assert (r.rv1 - r.rv2).item() == pytest.approx(51.69)
    assert (r.rv1 + r.hrv).item() == pytest.approx(76.26)
    stars = table("hi-doubles", DERIVED)
    assert stars.double_visits.tolist() == [32, 0, 0, 0, 0]
    assert parameters(b"", "0123") == 0
    with pytest.raises(ValueError, match="double-line"):
        parameters(b"a,b\n1,2\n", "123")


@pytest.mark.usefixtures("replay_data")
def test_air_scale_and_forecast(tmp_path):
    air = np.linspace(8418.0, 8784.0, 100)
    vac = vacuum(air)
    assert np.allclose(vac / air, 1.000275, atol=0.000001, rtol=0)
    assert np.allclose(
        air, vac / (1 + 2.735182e-4 + 131.4182 / vac**2 + 2.76249e8 / vac**4), atol=1e-7, rtol=0
    )
    pred = locked().query("model=='outer' and omitted==-1 and section=='calcium'").iloc[0]
    assert pred.gap == pytest.approx(62.51, abs=0.01)
    p = next(p for p in predicted() if p.label == "outer")
    assert np.allclose(np.trapezoid(p.shift, axis=1) / 100, [pred.rv1, pred.rv2])
    (tmp_path / "hi-rave-forecast.csv").write_text("changed")
    with pytest.raises(ValueError, match="predictions changed"):
        locked(tmp_path)


@pytest.mark.usefixtures("replay_data")
def test_blurring_does_not_introduce_light():
    sp = Spectra.load(TIC)
    fixed = np.where(np.isfinite(sp.flux), 1.0, np.nan)
    d, flux = transfer(replace(sp, flux=fixed), read(), config()[2])
    assert flux.shape == (len(sp.t), len(d.wave))
    assert np.allclose(flux, 1.0)
    assert np.max(abs(d.q.T @ d.y)) < 1e-8


def test_profiled_strengths_match_nnls():
    rng = np.random.default_rng(30512)
    x, z, y = rng.normal(size=(3, 45))
    a = np.stack([x, x * -1, x + 0.8 * y])
    b = np.stack([x, z, z * -1, y * 0.4])
    normal, free = pair_scores(y, a, b, 0.45)
    for i, f in enumerate(a):
        for j, s in enumerate(b):
            _, _, base = positive(y, f, s * 0)
            g = fit_gain(f @ f, f @ s, s @ s, y @ f, y @ s)
            rss = nnls(np.column_stack([f, s]), y)[1] ** 2
            assert y @ y - rss == pytest.approx(g + base)
            assert free[i, j] == pytest.approx(g + base)
            assert normal[i, j] <= free[i, j] + 1e-9
            assert normal[i, j] == pytest.approx(positive(y, 0.45 * f + 0.55 * s, s * 0)[2])
    check = table("hi-rave-noise", RESULTS)
    gain = table("hi-rave-velocity", RESULTS)
    for rec in gain[gain.region.isin(["metals", "triplet", "optical"])].itertuples():
        t = check[(check.template == rec.template) & (check.section == rec.region)]
        assert len(t) == 8 and np.allclose(t.actual, rec.gap52 - rec.gap63)
