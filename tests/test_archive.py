"""End-to-end invariants for the saved archive sample, including failures and omissions."""

from hashlib import sha256
from pathlib import Path

import numpy as np
import pandas as pd
import pytest
from astropy.coordinates import SkyCoord, get_body_barycentric
from astropy.time import Time
from numpy.testing import assert_allclose

from eclipsetiming.core import BJD0, DAY, DERIVED, PRIMARY, RESULTS, C, table, targets, write_csv
from eclipsetiming.ground import predict_phases
from eclipsetiming.orbit import rms
from eclipsetiming.predictions import ephemerides
from eclipsetiming.score import frozen
from eclipsetiming.spectra import Spectra
from eclipsetiming.tess import measure
from eclipsetiming.timing import historical
from eclipsetiming.uncertainty import coverage, pointing


def test_preserve_tables(tmp_path: Path):
    path = tmp_path / "row.csv"
    data = pd.DataFrame({"numbers": [1.0, 2.0, 3.0]})
    write_csv(data, path)
    write_csv(data, path)
    with pytest.raises(FileExistsError):
        write_csv(data * 2, path)
    assert_allclose(pd.read_csv(path).numbers, data.numbers)


@pytest.mark.usefixtures("replay_data")
def test_archive_accounting_and_coverage():
    visits = table("visits", DERIVED)
    assert len(visits) == 27 and visits.kept.sum() == 158352
    off = visits[visits.kept == 0]
    assert list(zip(off.tic, off.sector, strict=True)) == [(135422623, 37)]
    events = table("events", DERIVED)
    with np.load(DERIVED / "curves.npz", allow_pickle=False) as arrays:
        assert len(arrays.files) == 26
        assert all(len(arrays[f"t{v.tic}_s{v.sector}"]) == v.kept for v in visits.itertuples() if v.kept)
    m = events.merge(table("timings"), on=["tic", "sector", "cycle"], how="outer", validate="one_to_one")
    assert len(m) == 990
    assert_allclose(m.offset_s_x, m.offset_s_y, rtol=0, atol=0.00013, equal_nan=False)
    assert_allclose(m.exposures_x, m.exposures_y)
    g = coverage(targets(), events)
    flagged = g[g.flag]
    assert set(zip(flagged.tic, flagged.sector, flagged.cycle, strict=True)) == {
        (135422623, 100, 1723.0),
        (289095474, 78, 1918.5),
    }


def test_light_loss_maps():
    field = table("localization", DERIVED)
    assert len(field) == 52 and field.peak_in_aperture.all()
    assert field.n.sum() == 990
    assert (field.offset_arcsec < 7.1).all()
    assert (field.lost_e_s > 0).all()


def test_replay_forecast_and_excluded_event():
    o = targets().loc[PRIMARY[0]]
    original, matched = historical(o, table("events", DERIVED))
    assert original == pytest.approx(-681.273, abs=0.002)
    assert len(matched) == 17 and 1886.0 not in set(matched.cycle)
    assert matched.offset_s.median() == pytest.approx(-723.8164, abs=0.001)
    assert matched.prediction_error_s.abs().median() == pytest.approx(47.336, abs=0.003)
    high = table("s100-bright-sky")
    [(fit, _, _)] = list(measure(o, high.btjd.to_numpy(), high.electrons_second.to_numpy(), 200.0 / DAY))
    assert fit["cycle"] == 1886.0 and fit["exposures"] == 113
    assert fit["offset_s"] == pytest.approx(-738.904, abs=0.003)


def test_all_sector_scores_and_sparse_omissions():
    s = table("sectors", RESULTS)
    assert len(s) == 19 and (s.gaia_error_s.abs() < s.fixed_error_s.abs()).all()
    assert len(table("chronological", RESULTS)) == 9
    timed = table("timing", RESULTS)
    assert set(timed[timed.gaia_rms_s.isna()].tic) == {135422623, 350100733}
    for tic, linear, orbit in [(360951739, 371.1412, 17.8988), (289095474, 225.6018, 20.856)]:
        d = s[s.tic == tic]
        assert rms(d.fixed_error_s) == pytest.approx(linear, abs=0.001)
        assert rms(d.gaia_error_s) == pytest.approx(orbit, abs=0.001)


@pytest.mark.usefixtures("replay_data")
def test_spectra_periods_and_counterevidence():
    tab = table("spectral-velocity", RESULTS)
    assert sum(len(Spectra.load(tic).t) for tic in targets().index) == 115
    for row in tab.itertuples():
        ref = targets().loc[row.tic]
        assert abs(row.period_days - ref.inner_days) < 0.00011
    assert (tab.loc[tab.tic == PRIMARY[1], "A"] > 0).all()
    assert (tab.loc[tab.tic == PRIMARY[1], "timing_A"] < 0).all()
    r = table("rave-shapes", RESULTS)
    for _, d in r.groupby(["window", "resolution"]):
        assert d.iloc[d.weighted_sse.argmin()].model == "co"


def test_earlier_clock_is_unchanged():
    assert sha256((RESULTS / "historical-predictions.csv").read_bytes()).hexdigest() == (
        "0bdeead1f8f19c6813f4681eb5e2b5efb1ed61c9cf46b35c20e021666dd9848a"
    )
    old = table("historical-predictions", RESULTS)
    events = table("events", DERIVED)
    for tic, frame in old.groupby("tic"):
        o = targets().loc[tic]
        predicted = ephemerides(o, frame.cycle.to_numpy(), events)
        assert_allclose(predicted.btjd_orbit, frame.btjd_orbit, atol=1.0e-8, rtol=0)
        # Phase linearization inside the fitted eclipse contributes <0.2 s here.
        for k, model in enumerate(["btjd_constant", "btjd_orbit"]):
            q = predict_phases(o, frame[model].to_numpy(), events)[k]
            assert np.max(abs(q - frame.cycle)) * DAY * o.inner_days < 0.2


def test_ground_nights_and_raw_selection():
    d = table("wasp-sensitivity", RESULTS)
    t = d[(d.year == "all") & (d.setting == "slope")].set_index("series")
    assert t.loc["corrected", "linear_min"] == 15.0
    assert t.loc["matched_raw", "linear_min"] == 14.5
    assert t.loc["raw", "nights"] == 23 and t.loc["corrected", "nights"] == 21
    assert t.loc["corrected", "deletions_favour_wide"] == 21
    g = table("ground", RESULTS).query("block_days == 14").query("tic == 135422623").set_index("source")
    assert g.loc["WASP", "gain_lo"] > 0
    assert g.loc["WASP_raw", "gain_lo"] < 0 < g.loc["WASP_raw", "gain_hi"]


def test_forecast_dates_and_camera():
    visits = pointing(targets())
    forecast = frozen()
    assert len(forecast) == 956 and forecast.est_utc.str.startswith("2027-").all()
    for tic, count in [(360951739, 22), (289095474, 34), (135422623, 20)]:
        o = targets().loc[tic]
        d = forecast[forecast.tic == tic]
        assert sum(d.planned_sector == visits.loc[tic, "sector"]) == count
        assert_allclose(np.diff(d.cycle), 1.0)
        assert_allclose((d.btjd_orbit - d.btjd_constant) * DAY, d.shift_s, rtol=0, atol=0.001)
        t = Time(d.est_utc.to_numpy(dtype=str), format="isot", scale="utc").tdb
        pos = get_body_barycentric("earth", t).xyz.to_value("km")
        n = SkyCoord(o.ra, o.dec, unit="deg").cartesian.xyz.value
        assert np.max(abs((t.jd - BJD0 - d.btjd_orbit) * DAY + n @ pos / C)) < 0.51


def test_synthetic_controls_and_pipeline():
    controls = table("injections", RESULTS)
    assert len(controls) == 12 and controls.bounded.sum() == 0
    fixed = controls[controls.sign == 0]
    assert fixed.recovered_A.abs().max() < 0.026
    assert (fixed.cv_fixed_s < fixed.cv_orbit_s).all()
    shifted = controls[controls.sign != 0]
    assert (abs(shifted.true_A - shifted.recovered_A) < 0.08).all()
    assert (shifted.cv_orbit_s < shifted.cv_fixed_s).all()
    pipeline = table("pipeline", RESULTS)
    second = pipeline[pipeline.tic == PRIMARY[1]]
    assert (second.sectors == 11).all() and len(second) == 2
    assert second.gaia_rms_s.max() < 12.0
    transfer = table("pipeline-transfer", RESULTS)
    assert set(transfer.sector) == {93, 100} and (transfer.training == 6).all()
    assert transfer.loc[transfer.model == "orbit", "error_s"].abs().max() < 47
    assert transfer.loc[transfer.model == "linear", "error_s"].abs().min() > 200


def test_along_scan_and_brightness_coverage():
    scan = table("astrometry", RESULTS)
    assert len(scan) == 12
    assert (scan.orbit_rms_mas < scan.baseline_rms_mas).all()
    outside = scan[scan.fit != "all"]
    assert outside.orbit_rms_mas.max() < 0.2
    matches = table("scan-flux", DERIVED)
    assert matches.transit_id.nunique() == len(matches) == 295
    coverage = table("photocentre", RESULTS)
    assert coverage[coverage.tic.isin(PRIMARY)].held.sum() == 4


def test_historical_velocities_and_aliases():
    d = table("fleming-epochs", RESULTS)
    periods = table("fleming-periods", RESULTS)
    assert len(d) == 15 and len(periods) == 13
    assert d.hjd.min() == 2446422.99 and d.hjd.max() == 2446874.82
    assert periods.period_days.between(1.3717, 1.3720).all()
    assert periods.delta_to_tess_s.iloc[0] == pytest.approx(35.77, abs=0.05)
    trial = table("fleming-transfer", RESULTS)
    assert trial.old_free_offset_cycles.min() > 0.06
    assert (trial.old_prediction_rms_kms > 4 * trial.gaia_rms_kms).all()
