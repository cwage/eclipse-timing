"""Check the window coverage and propagate astrometric and sampling uncertainty."""

import argparse
from pathlib import Path

import numpy as np
import pandas as pd
import tess_stars2px as tesspoint
from astropy.coordinates import SkyCoord, get_body_barycentric
from astropy.time import Time
from astropy.utils import iers

from .core import AU, BJD0, DAY, DERIVED, PRIMARY, RESULTS, C, table, targets, write_csv
from .orbit import covariance, design, elements, gaia_days, orbit_table, projected, rms, solve, summaries
from .predictions import ephemerides
from .tess import windows
from .timing import groups, validate

# Dates (UTC) from the TESS Science Support Center, 2026-12-19. These are approximate.
SCHEDULE = {114: ("2027-02-13", "2027-03-14"), 124: ("2027-11-15", "2027-12-14")}
DRAWS = 2048
HD = 135422623


def coverage(stars, events):
    rows = []
    with np.load(DERIVED / "curves.npz", allow_pickle=False) as data:
        for (tic, sector), frame in events.groupby(["tic", "sector"]):
            o = stars.loc[tic]
            t = data[f"t{tic}_s{sector}"][:, 0]
            for (n, idx, x), obs in zip(windows(o, t), frame.itertuples(), strict=True):
                if n != obs.cycle or len(idx) != obs.exposures:
                    raise ValueError("Window mismatch")
                q = x - obs.offset_s / o.inner_days / DAY
                near = abs(q).min() / o.sigma_phase
                gap = (q[q > 0].min() - q[q < 0].max()) * o.inner_days * 1440
                rows.append(
                    dict(
                        tic=tic,
                        sector=sector,
                        cycle=n,
                        nearest_sigma=near,
                        gap_min=gap,
                        boundary=obs.boundary,
                        flag=obs.boundary or near > 1.0,
                    )
                )
    return pd.DataFrame(rows)


def within_slope(o, d):
    """Hold only the differences within sectors. Refit one common inner period."""
    arr = np.column_stack((design(o, d.cycle)[:, 1:], d.offset_s.to_numpy()))
    sec = d.sector.to_numpy()
    for sector in np.unique(sec):
        mask = sec == sector
        arr[mask] -= arr[mask].mean(axis=0)
    x, y = arr[:, :2], arr[:, 2]
    b = solve(x, y)
    return b[1], rms(y - x[:, :1] @ solve(x[:, :1], y)), rms(y - x @ b)


def influence(o, d):
    """Delete each sector once, keeping the absolute 2007 reference clock fixed."""
    s = summaries(d, o.name)
    mat = design(o, s.cycle)
    y = s.offset.to_numpy()
    reference = design(o, np.array([-3000]))
    linear = solve(mat[:, :2], y)
    out = []
    for k in [0, *s.index]:
        keep = s.index != k
        if sum(keep) < 3:
            continue
        b = solve(mat[keep], y[keep])
        row = dict(
            tic=o.name,
            omitted=k,
            scale=b[2],
            fitted_inner_days=o.inner_days + b[1] / DAY,
            epoch_offset_s=b[0],
        )
        if o.name == HD:
            row["cycle_minus3000_diff_min"] = ((reference @ b - reference[:, :2] @ linear) / 60).item()
        out.append(row)
    return out


def blocks(o, events, s, fit, rng, reps):
    """Circular blocks of two consecutive residuals, retaining the trend and window sizes."""
    d = events[(events.tic == o.name) & (events.cycle % 1 == 0)]
    columns = []
    for sector in s.index:
        chunk = d[d.sector == sector].sort_values("cycle")
        pred = design(o, chunk.cycle) @ fit
        diff = chunk.offset_s.to_numpy() - pred
        n = len(diff)
        start = rng.integers(n, size=(reps, (n + 1) // 2))
        indices = ((start[..., None] + np.arange(2)) % n).reshape(reps, -1)[:, :n]
        medians = np.median(pred + diff[indices], axis=1)
        # Preserve the actual sector offset in the absence of sampling noise.
        columns.append(medians - np.median(medians) + s.offset.loc[sector])
    return np.column_stack(columns)


def batch_design(o, n, params):
    z, _ = projected(gaia_days(o.epoch_btjd + o.inner_days * n), params)
    return np.stack([np.ones_like(z), np.broadcast_to(n, z.shape), z], axis=2)


def sample(o, catalog, events, reps):
    s = summaries(events, o.name)
    n = s.cycle.to_numpy()
    b = solve(design(o, n), s.offset)
    rng = np.random.default_rng(o.name + 2027)
    params = rng.multivariate_normal(elements(o), covariance(catalog), size=reps, method="cholesky")
    mock = blocks(o, events, s, b, rng, reps)
    a = batch_design(o, n, params)
    beta = (np.linalg.pinv(a) @ mock[..., None])[:, :, 0]
    factor = params[:, 1] / params[:, 0] * np.sin(np.deg2rad(params[:, 3]))
    k = 2 * np.pi * AU * factor / (DAY * params[:, 5] * np.sqrt(1 - params[:, 4] ** 2))
    results = dict(
        tic=o.name,
        draw=np.arange(reps),
        epoch_shift_s=beta[:, 0],
        period_shift_s=beta[:, 1],
        scale=beta[:, 2],
        signed_k_kms=k * beta[:, 2],
        wide_period_d=params[:, 5],
        projected_au=abs(beta[:, 2]) * factor,
    )
    if o.name in PRIMARY:
        group = groups(o, n)
        # How sensitive is the original prediction test to the Gaia solution alone?
        errors = np.empty_like(mock)
        y = s.offset.to_numpy()
        for g in np.unique(group):
            train = group != g
            coeff = np.linalg.pinv(a[:, train]) @ y[train]
            errors[:, ~train] = y[~train] - np.einsum("ijk,ik->ij", a[:, ~train], coeff)
        results["orbit_only_cv_s"] = rms(errors, axis=1)
    return params, beta, pd.DataFrame(results)


def earth_time(o, btjd):
    """Approximate geocentric UTC for planning. Neglect topocentric and sub-second terms."""
    direction = SkyCoord(o.ra, o.dec, unit="deg").cartesian.xyz.value
    jd = np.asarray(btjd) + BJD0
    arrival = Time(jd, format="jd", scale="tdb")
    for _ in range(3):
        pos = get_body_barycentric("earth", arrival).xyz.to_value("km")
        arrival = Time(jd - (direction @ pos) / (C * DAY), format="jd", scale="tdb")
    with iers.conf.set_temp("auto_download", False):
        utc = arrival.utc
    utc.precision = 0
    return utc.isot


def pointing(stars):
    """Cross-check the published planned geometry against every archived TESS detection."""
    info = tesspoint.tess_stars2px_function_entry(
        stars.index.to_numpy(), stars.ra.to_numpy(), stars.dec.to_numpy()
    )
    df = pd.DataFrame(
        dict(
            zip(
                ["tic", "ecl_lon", "ecl_lat", "sector", "camera", "ccd", "column", "row"],
                info[:8],
                strict=True,
            )
        )
    )
    visits = table("visits", DERIVED)
    fields = ["tic", "sector", "camera", "ccd"]
    expected = visits[visits.kept > 0][fields]
    if set(expected.itertuples(index=False, name=None)) != set(
        df[df.sector <= 111][fields].itertuples(index=False, name=None)
    ):
        raise RuntimeError("Pointing approximation changed for historical observations")
    lookup = df[df.sector.between(112, 125)].copy()
    lookup["start"] = lookup.sector.map({k: v[0] for k, v in SCHEDULE.items()})
    lookup["stop"] = lookup.sector.map({k: v[1] for k, v in SCHEDULE.items()})
    if lookup.start.isna().any() or set(lookup.tic) != {*PRIMARY, HD}:
        raise RuntimeError("Recheck the mission schedule")
    return lookup.set_index("tic", verify_integrity=True)


def calendar(o, events, params, beta, visit):
    bounds = Time(["2026-12-31", "2028-01-02"], scale="tdb").jd - BJD0
    n = np.arange(*np.rint((bounds - o.epoch_btjd) / o.inner_days).astype(int))
    frame = ephemerides(o, n, events)
    # YYYY-MM-DD strings compare lexically. Planned dates only, actual cadences may differ.
    frame["est_utc"] = earth_time(o, frame.btjd_orbit)
    date = frame.est_utc.str[:10]
    keep = (date >= "2027-01-01") & (date < "2028-01-01")
    frame["planned_sector"] = np.where((date >= visit.start) & (date < visit.stop), visit.sector, 0)
    frame["status"] = "sparse" if o.name == HD else "primary"
    nominal = (frame.btjd_orbit - frame.btjd_reference).to_numpy() * DAY
    offsets = []
    for start in range(0, len(n), 32):
        x = batch_design(o, n[start : start + 32], params)
        offsets.append(np.einsum("ijk,ik->ij", x, beta))
    dist = np.column_stack(offsets) - nominal
    frame["orbit_lo_s"], frame["orbit_hi_s"] = np.quantile(dist, [0.025, 0.975], axis=0)
    s = summaries(events, o.name)
    x = design(o, s.cycle)
    full = design(o, n)
    changes = []
    for sector in s.index:
        ix = s.index != sector
        changes.append(full @ solve(x[ix], s.offset.to_numpy()[ix]) - nominal)
    frame["omit_lo_s"] = np.min(changes, axis=0)
    frame["omit_hi_s"] = np.max(changes, axis=0)
    return frame[keep]


def run(folder, reps=DRAWS):
    stars = targets()
    events = table("events", DERIVED)
    covars = orbit_table(DERIVED)
    flags = coverage(stars, events)
    print(flags[flags.flag].round(2).to_string(index=False))
    e = events.merge(
        flags[["tic", "sector", "cycle", "flag", "nearest_sigma"]],
        on=["tic", "sector", "cycle"],
        validate="1:1",
    )
    slopes, omit, draws, forecasts = [], [], [], []
    plan = pointing(stars)
    for tic, o in stars.iterrows():
        omit.extend(influence(o, e))
        for label, chunk in [
            ("all", e),
            ("quality", e[~e.flag]),
            ("half_sigma", e[(e.nearest_sigma <= 0.5) & ~e.flag]),
        ]:
            d = chunk[(chunk.tic == tic) & (chunk.cycle % 1 == 0)]
            s = summaries(chunk, tic)
            x = design(o, s.cycle)
            y = s.offset.to_numpy()
            scale = solve(x, y)[2]
            individual = solve(design(o, d.cycle), d.offset_s)[2]
            slope, fixed, wide = within_slope(o, d)
            deleted = [within_slope(o, d[d.sector != sector])[0] for sector in s.index]
            row = dict(
                tic=tic,
                selection=label,
                events=len(d),
                medians_A=scale,
                individual_A=individual,
                within_A=slope,
                within_fixed_s=fixed,
                within_wide_s=wide,
                within_omit_low=min(deleted),
                within_omit_high=max(deleted),
            )
            if tic in PRIMARY:
                row["cv_rms_s"] = rms(validate(x, y, groups(o, s.cycle.to_numpy())))
            slopes.append(row)
        if tic not in plan.index:
            continue
        params, beta, report = sample(o, covars.loc[o.source_id], e, reps)
        draws.append(report)
        forecast = calendar(o, e, params, beta, plan.loc[tic])
        forecasts.append(forecast)
        possible = forecast[forecast.planned_sector > 0]
        print(
            tic,
            "scale and signed K",
            report[["scale", "signed_k_kms"]].quantile([0.025, 0.5, 0.975]).round(3),
        )
        print(
            len(possible),
            "in schedule",
            possible[["shift_s", "orbit_lo_s", "orbit_hi_s", "omit_lo_s", "omit_hi_s"]]
            .agg(["min", "median", "max"])
            .round(1),
        )
    for name, data in [
        ("coverage", flags),
        ("within", pd.DataFrame(slopes)),
        ("influence", pd.DataFrame(omit)),
        ("sampling", pd.concat(draws)),
        ("pointings", plan.reset_index()),
        ("predictions-2027", pd.concat(forecasts)),
    ]:
        write_csv(data, folder / f"{name}.csv")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=RESULTS)
    parser.add_argument("--draws", type=int, default=DRAWS)
    args = parser.parse_args()
    run(args.out, args.draws)
