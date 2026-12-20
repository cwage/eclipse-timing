"""Independent checks of the timing-only search, model comparison and display."""

import json
from shutil import copyfile

import numpy as np
import pandas as pd
import pytest
from numpy.testing import assert_allclose

from eclipsetiming import free_kepler as elliptical
from eclipsetiming import free_medians
from eclipsetiming import free_period as period
from eclipsetiming.core import DAY, DERIVED, PRIMARY, RESULTS, ROOT, C, table
from eclipsetiming.free_archive import loss
from eclipsetiming.free_compare import candidates, components
from eclipsetiming.free_spectra import phase_speed, velocity
from eclipsetiming.spectra import CA, WAVE, Spectra
from tools import periods


def test_reader_example_verifies_only_the_rebuilt_products(tmp_path, capsys):
    for path in [*RESULTS.glob("free-period-*.csv"), *(ROOT / "figures").glob("free-period*")]:
        if path.name not in {"free-period-midpoints.csv", "free-period-light.csv"}:
            copyfile(path, tmp_path / path.name)
    periods.verify(tmp_path)
    periods.summary(tmp_path)
    report = capsys.readouterr().out
    assert "17 tables, 4 plots and the offline viewer" in report
    assert (
        "TIC 360951739   TESS sine (primary) 912.2   TESS ellipse 899.5   Gaia sky motion 895.1"
        in report
    )
    assert "956.5 days from 105 eclipses, 181.8 days from 6 sector medians" in report
    assert "420 days in 28 of 29 spectra" in report
    assert (
        "TIC 289095474   TESS sine (primary) 748.7   TESS ellipse 745.3   Gaia sky motion 744.4"
        in report
    )
    assert "749.0 days from 200 eclipses, 752.5 days from 9 sector medians" in report
    assert "375 days in 20 of 39 spectra" in report
    (tmp_path / "free-period-archive.csv").write_bytes(b"changed")
    with pytest.raises(ValueError, match="free-period-archive.csv differs"):
        periods.verify(tmp_path)
    (tmp_path / "extra.csv").touch()
    with pytest.raises(ValueError, match="extra.csv"):
        periods.verify(tmp_path)


def test_median_search_replays_all_omissions(tmp_path):
    free_medians.run(tmp_path)
    results = table("free-period-medians", tmp_path)
    pd.testing.assert_frame_equal(results, table("free-period-medians", RESULTS), rtol=1e-7, atol=1e-6)
    peaks = table("free-period-peaks", RESULTS)
    for tic, seasons in zip(PRIMARY, [5, 7], strict=True):
        original = peaks[(peaks.tic == tic) & (peaks["rank"] == 1)].set_index("sample")
        check = results[results.tic == tic].set_index("omit")
        assert check.index.tolist() == list(range(-1, seasons))
        expected = original.loc[["deep", *[f"omit-{i}" for i in range(seasons)]]]
        assert_allclose(check.event_period_d, expected.period_d)
        assert_allclose(check.event_rms_s, expected.rms_s)
        assert_allclose(check.events, expected.n)
        assert_allclose(check.sectors, expected.sectors)
        assert check.loc[-1, "median_period_d"] == pytest.approx(original.loc["median", "period_d"])
        assert (check.event_rms_s <= check.refit_rms_s).all()
        assert (check.refit_rms_s <= check.median_on_events_s).all()


def test_six_medians_against_individual_timings():
    results = table("free-period-medians", RESULTS)
    row = results[(results.tic == PRIMARY[0]) & (results.omit == 0)].iloc[0]
    d = period.sample(table("events", DERIVED), PRIMARY[0])
    d = d[~d.sector.isin([11, 12])]
    med = d.groupby("sector").median()
    assert len(d) == row.events == 105
    assert len(med) == row.sectors == 6
    assert row.median_period_d == pytest.approx(181.81, abs=0.01)
    assert row.runner_up_d == pytest.approx(362.13, abs=0.01)
    assert row.event_period_d == pytest.approx(956.48, abs=0.01)

    # Independently score the same six-point curve at all 105 dates.
    def design(t, days):
        angle = 2 * np.pi * t / days
        return np.column_stack([np.ones(len(t)), t, np.sin(angle), np.cos(angle)])

    x = design(med.t, row.median_period_d)
    beta = np.linalg.lstsq(x, med.y, rcond=None)[0]
    assert_allclose(np.sqrt(np.mean((med.y - x @ beta) ** 2)), row.median_rms_s, atol=1e-6)
    assert row.median_rms_s < row.runner_up_rms_s < 0.36
    weights = 1 / np.sqrt(len(med) * d.groupby("sector").t.transform("size").to_numpy())
    X = design(d.t, row.median_period_d) * weights[:, None]
    y = d.y.to_numpy() * weights
    assert_allclose(np.linalg.norm(y - X @ beta), row.median_on_events_s, atol=1e-6)
    refit = np.linalg.lstsq(X, y, rcond=None)[0]
    assert_allclose(np.linalg.norm(y - X @ refit), row.refit_rms_s, atol=1e-6)


def artificial():
    # Vary run sizes so equal weight per run cannot silently become equal per event.
    rng = np.random.default_rng(803)
    dates = np.concatenate(
        [day + np.arange(i + 8) for i, day in enumerate((-1150, -720, -600, -210, 115, 510, 875, 1175))]
    )
    sector = np.repeat(np.arange(8), np.arange(8, 16))
    return pd.DataFrame(
        dict(t=dates, y=rng.normal(0, 80, len(dates)), sector=sector, season=sector // 2)
    )


def test_projected_scan_matches_direct_weighted_solutions():
    d = artificial()
    w = period.weights(d)
    assert_allclose(np.bincount(d.sector, weights=w), 1 / 8)
    freq = 1 / np.array([100.0, 435.0, 800.0, 3000.0])
    y = np.stack([d.y.to_numpy(), d.y.to_numpy()[::-1]], axis=1)
    scan = period.Scan(d.t.to_numpy(), w, freq)
    reduced = scan.baseline(y) - scan.gain(y)
    for j, f in enumerate(freq):
        angle = 2 * np.pi * f * d.t
        full = np.column_stack([np.ones(len(d)), d.t, np.sin(angle), np.cos(angle)])
        X = full * np.sqrt(w[:, None])
        Y = y * np.sqrt(w[:, None])
        e = Y - X @ np.linalg.lstsq(X, Y, rcond=None)[0]
        assert_allclose(reduced[j], (e**2).sum(axis=0), rtol=1e-10)
    p, gain, base = scan.trials(y)
    assert_allclose(base - gain, reduced.min(axis=0))
    assert_allclose(p, 1 / freq[reduced.argmin(axis=0)])


def test_recover_injected_period_and_keep_cycle_clock_free():
    d = artificial()
    t = d.t.to_numpy()
    signal = 300 * np.sin(2 * np.pi * t / 645.67 + 1.2)
    d["y"] = signal + 0.2 * t - 350
    for delta in (0, 1000 + 0.5 * t):
        peaks, _ = period.search(d.assign(y=d.y + delta), np.linspace(*period.BOUNDS, 1501))
        assert peaks[0]["period_d"] == pytest.approx(645.67, abs=1e-4)
        assert peaks[0]["amplitude_s"] == pytest.approx(300, abs=1e-4)
        assert peaks[0]["rms_s"] < 1e-4


def test_timing_input_rejects_mixed_cycle_counts():
    d = table("events", DERIVED)
    changed = d.copy()
    changed.loc[d.tic == PRIMARY[0], "offset_s"] += np.arange((d.tic == PRIMARY[0]).sum()) ** 2
    with pytest.raises(ValueError, match="Inconsistent short clock"):
        period.sample(changed, PRIMARY[0])


def test_all_season_scores_against_lstsq():
    d = artificial()
    t = d.t.to_numpy()
    phase = 0.62
    ecc = 0.55
    f = 1 / 509.3
    u = elliptical.kepler(2 * np.pi * f * t + phase, ecc)
    calc = elliptical.Scores(d)
    costs = calc.cost(u[None, :])[0]
    for omit, score in zip(calc.omit, costs, strict=True):
        test = d[d.season != omit]
        x = elliptical.ellipse(test.t.to_numpy(), f, ecc, phase)
        _, rms = period.fit(x, test.y.to_numpy(), period.weights(test))
        assert score == pytest.approx(rms**2, abs=1e-8)


def test_ellipse_derivatives_and_recovery():
    d = artificial()
    t = d.t.to_numpy()
    p = np.array([1000 / 675, 0.37, 2.3, 29.0, 66.0, 140.0, -220.0])
    y, jac = elliptical.evaluate(p, t)
    for j, h in enumerate(np.eye(len(p)) * 1e-6):
        change = elliptical.evaluate(p + h, t)[0] - elliptical.evaluate(p - h, t)[0]
        assert_allclose(jac[:, j], change / 2e-6, atol=2e-6)
    d["y"] = y
    _, peaks, failures = next(
        elliptical.solve_grid(d, np.linspace(*period.BOUNDS, 361), np.array([0.2, 0.4, 0.6]), 12)
    )
    assert peaks[0]["period_d"] == pytest.approx(675, abs=1e-4)
    assert peaks[0]["ecc"] == pytest.approx(0.37, abs=1e-6)
    assert peaks[0]["rms_s"] < 1e-5


@pytest.mark.parametrize("center", [True, False])
def test_refitted_block_losses(center):
    rng = np.random.default_rng(512)
    idx = np.repeat(np.arange(11), 9)
    x = np.column_stack((np.ones(len(idx)), rng.normal(size=(len(idx), 6))))
    y = rng.normal(size=len(idx))
    blocks = rng.multinomial(11, np.ones(11) / 11, size=9)
    ss, _ = loss(x, y, idx, blocks, center)
    if center:
        x = np.column_stack((x[:, 1:], np.eye(11)[idx]))
    for i, row in enumerate(blocks):
        times = np.repeat(np.arange(len(idx)), row[idx])
        beta = np.linalg.lstsq(x[times], y[times], rcond=None)[0]
        assert ss[i] == pytest.approx(np.sum((y[times] - x[times] @ beta) ** 2), abs=1e-8)


@pytest.mark.parametrize("tic", PRIMARY)
def test_replay_scores_and_all_points(tic):
    events = table("events", DERIVED)
    d = period.sample(events, tic)
    fits = dict(candidates(RESULTS, tic))
    estimates = table("free-period-ellipses", RESULTS)
    scores = table("free-period-ellipse-held", RESULTS)
    for season, g in d.groupby("season"):
        row = estimates[
            (estimates.tic == tic) & (estimates.omit == season) & (estimates["rank"] == 1)
        ].iloc[0]
        expected = scores[(scores.tic == tic) & (scores.season == season)].set_index("sector")
        diff = g.y.to_numpy() - sum(components(row, g.t.to_numpy()))
        assert_allclose(
            g.assign(error=diff).groupby("sector").error.median(), expected.periodic_s, atol=1e-6
        )
    name = ROOT / "figures/free-period.html"
    prepared = name.read_text().split('id="data">')[1].split("</script>")[0]
    view = next(item for item in json.loads(prepared) if item["tic"] == tic)
    assert len(view["points"]) == len(d)
    for key in ("sine", "ellipse"):
        for trace, suffix in [("main", ""), ("other", "-other")]:
            resid = [v[1] - view[key][trace][int(i)] for i, v in view["points"].items()]
            assert np.sqrt(period.weights(d) @ np.square(resid)) == pytest.approx(
                fits[key + suffix].rms_s, abs=0.01
            )
    assert_allclose(
        view["days"] * DAY,
        np.median(
            np.diff(d.t)
            / np.diff(
                events.loc[(events.tic == tic) & (events.cycle % 1 == 0)].sort_values("cycle").cycle
            )
        )
        * DAY,
        atol=1e-4,
    )


def test_saved_light_only_periods():
    events = table("free-period-midpoints", RESULTS)
    summary = table("free-period-light", RESULTS)
    for row in summary.itertuples():
        q = events.loc[(events.tic == row.tic) & (events.source == row.source)]
        assert len(q) == row.n
        assert len(q.cycle.unique()) == row.n
        d = period.sample(q, row.tic)
        best = period.search(d)[0][0]
        assert best["period_d"] == pytest.approx(row.period_d, abs=1e-4)


@pytest.mark.parametrize("tic", PRIMARY)
def test_timing_derivative_and_orbital_phase(tic):
    t = np.linspace(-2310, 1510, 127)
    h = 1e-4
    for _, model in candidates(RESULTS, tic):
        lo = components(model, t - h)
        hi = components(model, t + h)
        numerical = C * (hi[1] - lo[1]) / (2 * h * DAY + hi[0] - lo[0])
        assert_allclose(velocity(model, t), numerical, atol=5e-7)
        epoch = 1658.7
        inner = 1.2
        nominal = epoch + np.arange(-1200, 2300, 0.25) * inner
        clock = nominal - period.PIVOT
        arrival = nominal + sum(components(model, clock)) / DAY
        short, v = phase_speed(model, arrival, inner, epoch)
        assert_allclose(short.reshape(-1, 4), np.tile([0, -1, 0, 1], (len(short) // 4, 1)), atol=1e-10)
        assert_allclose(v, velocity(model, clock), atol=1e-9)


def test_spectral_scores_reconcile_all_transits_and_intervals():
    loss = table("free-period-spectra", RESULTS)
    fits = table("free-period-folds", RESULTS)
    assert not loss.duplicated(["tic", "variant", "transit_id"]).any()
    for tic, n in zip(PRIMARY, [29, 39], strict=True):
        base = loss[(loss.tic == tic) & (loss.variant == "base")]
        assert len(base) == n and base.group.nunique() == 6
        for key, model in candidates(RESULTS, tic):
            # Recover the date in the reference clock independently by Newton iteration.
            t = base.btjd.to_numpy() - period.PIVOT
            reference = t.copy()
            for _ in range(3):
                derivative = (1 + model.trend_s_per_kd / (1000 * DAY)) * (
                    1 + velocity(model, reference) / C
                )
                reference -= (reference - t + sum(components(model, reference)) / DAY) / derivative
            assert_allclose(base[key + "_kms"], velocity(model, reference), atol=1e-7)
    for (tic, variant, name), sub in fits.groupby(["tic", "variant", "model"]):
        data = loss[(loss.tic == tic) & (loss.variant == variant)]
        sums = data.groupby("group")[name].agg(["size", "sum"])
        assert_allclose(sub.n, sums["size"])
        assert_allclose(sub.sse, sums["sum"], atol=1e-9)


@pytest.mark.parametrize("tic", PRIMARY)
def test_calcium_samples_match_included_spectra(tic):
    sp = Spectra.load(tic)
    pixels = table("free-period-lines", RESULTS)
    q = pixels[pixels.tic == tic]
    row = pd.Index(sp.transit).get_indexer(q.transit_id.astype("int64"))
    col = pd.Index(WAVE.round(4)).get_indexer(q.nm)
    assert set(row) == set(range(len(sp.t)))
    assert (col >= 0).all()
    assert_allclose(WAVE[col], q.nm, rtol=0, atol=1e-10)
    assert_allclose(sp.flux[row, col], q.flux, rtol=0, atol=1e-10)
    noise = np.nanmedian(sp.noise, axis=1)
    assert_allclose((np.median(noise) / noise[row]) ** 2, q.weight, rtol=1e-9)

    # Account for every usable sample in each 300 km/s window.
    for line, center in enumerate(CA, start=1):
        keep = np.isfinite(sp.flux) & (abs(C * (WAVE / center - 1)) < 300)
        keep[keep.sum(axis=1) <= 2] = False
        use = q.line == line
        assert keep.sum() == use.sum()
        assert keep[row[use], col[use]].all()


def test_calcium_score_from_published_wavelengths_and_flux():
    pixels = table("free-period-lines", RESULTS)
    scores = table("free-period-spectra", RESULTS)
    transits = scores[scores.variant == "base"].set_index("transit_id")
    assert not pixels.duplicated(["transit_id", "nm"]).any()
    assert set(pixels.transit_id) == set(transits.index)
    assert set(pixels.line) == {1, 2, 3}
    for k in ("ellipse", "ellipse-other"):
        cost = pixels.weight * (pixels[k] - pixels.flux) ** 2
        assert_allclose(
            cost.groupby(pixels.transit_id).sum().loc[transits.index], transits[k], atol=1e-9
        )
    factors = table("free-period-speed", RESULTS)
    assert (factors.omit.eq(-1) == factors.sse.isna()).all()
    assert (factors.pair_scale.abs() <= 6).all()
    assert (factors.slow_scale.abs() <= 9).all()
