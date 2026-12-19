"""Trace the 19-hour clip to its original TESS and Gaia measurements."""

import argparse
from pathlib import Path

import numpy as np
import pandas as pd
from astropy.timeseries import LombScargle

from .core import BJD0, DAY, DERIVED, RESULTS, table, write_csv
from .spectra import btjd, read_rvs

TIC = 33445288
SOURCE = "5037281478908669184"
PERIOD, EPOCH = 0.7985752, 2459130.7043
HOURS = 24 * PERIOD
CYCLE = 2262


def prepare(tess):
    folder = tess / "data/blinkers"
    p = folder / "full-cadence"
    ap = table("tic33445288-aperture", p)
    use = ap[ap.sector == 97].copy()
    use["hour"] = (use.bjd_tdb - (EPOCH + CYCLE * PERIOD)) * 24
    clip = use.loc[(use.hour > -5) & (use.hour < 34)].copy()
    if len(clip) != 702 or not np.allclose(np.diff(clip.bjd_tdb) * DAY, 200, rtol=0.001):
        raise ValueError("Unexpected sequence of exposures")
    dips = table("tic33445288-pair", p)
    sectors = table("tic33445288-sectors", p)
    if dips.duplicated(["phase", "orbit"]).any() or set(dips.sector) != {3, 30, 97, 104, 107}:
        raise ValueError("Duplicate or missing eclipses")
    cal = table("tic33445288-calcium", folder / "archival")
    rv = table(SOURCE + "-EPOCH_PARAMETERS_RVS_SINGLE", folder / "gaia4")
    g = cal.merge(rv, on="transit_id", validate="one_to_one")
    if (
        len(g) != 44
        or len(g) != len(cal)
        or len(g) != len(rv)
        or not g.source_id.eq(SOURCE).all()
        or not np.all(g.rv_validity_flag)
        or not np.all(g.outlier_status == 0)
        or not np.array_equal(g.radial_velocity, g.v_catalog)
        or np.max(abs(btjd(g.obs_time_rv) + BJD0 - g.bjd_tdb)) * DAY > 0.001
    ):
        raise ValueError("Gaia date, velocity or source mismatch")
    sp = read_rvs(g.iloc[0], folder / "gaia4")
    if not np.array_equal(np.sort(sp.transit), np.sort(g.transit_id.astype("int64"))):
        raise ValueError("Gaia spectra missing from clip support data")
    sp.save(TIC)
    write_csv(clip, DERIVED / "original-light.csv")
    write_csv(dips, DERIVED / "original-dips.csv")
    write_csv(sectors, DERIVED / "original-widths.csv")
    write_csv(
        g[["source_id", "transit_id", "bjd_tdb", "v_catalog", "radial_velocity_error", "v_combined"]],
        DERIVED / "original-speeds.csv",
    )


def design(hour):
    a = np.asarray(hour) * 2 * np.pi / HOURS
    return np.column_stack([np.ones_like(a), np.sin(a), np.cos(a)])


def fold(t):
    return ((np.asarray(t) - EPOCH) % PERIOD) * 24


def fit(t, y):
    x = design(fold(t))
    coeff = np.linalg.lstsq(x, y, rcond=None)[0]
    scatter = np.sqrt(np.mean((y - x @ coeff) ** 2))
    return coeff, scatter


def free(t, y):
    # No TESS clock supplied to the velocity period search.
    from scipy.optimize import minimize_scalar

    t = np.array(t) - min(t)
    s = LombScargle(t, y, fit_mean=True)
    f, p = s.autopower(minimum_frequency=0.1, maximum_frequency=10.0, samples_per_peak=20, method="fast")
    j = int(p.argmax())
    if j in (0, len(f) - 1):
        raise ValueError("Peak on period boundary")
    ans = minimize_scalar(
        lambda v: -s.power(v, method="cython"),
        bounds=(f[j - 1], f[j + 1]),
        method="bounded",
        options={"xatol": 1.0e-12},
    )
    return 1 / ans.x, -ans.fun


def run(out):
    g = table("original-speeds", DERIVED)
    dips = table("original-dips", DERIVED)
    reports = []
    for label in ["v_catalog", "v_combined"]:
        y = g[label].to_numpy()
        b, scatter = fit(g.bjd_tdb, y)
        period, power = free(g.bjd_tdb, y)
        reports.append(
            dict(
                label=label,
                n=len(g),
                p_days=period,
                delta_s=(period - PERIOD) * DAY,
                power=power,
                mean_kms=b[0],
                sine=b[1],
                cosine=b[2],
                amp_kms=np.hypot(*b[1:]),
                rms_kms=scatter,
            )
        )
    summary = pd.DataFrame(reports)
    print(summary.round(6).to_string(index=False))
    write_csv(summary, out / "original-motion.csv")
    rows = []
    for label, d in [
        ("all", dips),
        ("movie", dips[(dips.sector == 97) & dips.orbit.isin([CYCLE, CYCLE + 1])]),
    ]:
        for phi, group in d.groupby("phase"):
            h = group.fixed_pct
            rows.append(
                dict(
                    group=label,
                    phase=phi,
                    n=len(h),
                    min_pct=h.min(),
                    median_pct=h.median(),
                    max_pct=h.max(),
                )
            )
    write_csv(pd.DataFrame(rows), out / "original-depths.csv")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--tess", type=Path, help="Only import the precomputed local measurements")
    parser.add_argument("--out", type=Path, default=RESULTS)
    args = parser.parse_args()
    if args.tess:
        prepare(args.tess)
    else:
        run(args.out)
