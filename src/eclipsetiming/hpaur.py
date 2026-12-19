"""Transfer Lacy et al.'s published HP Aur ephemeris, retaining the eclipse bottoms."""

import argparse
from pathlib import Path

import numpy as np
import pandas as pd
from astropy.time import Time
from scipy.optimize import minimize_scalar

from .cohort_pixels import forecasts
from .core import BJD0, DAY, DERIVED, RESULTS, ROOT, table, write_csv
from .ground import bjd
from .orbit import kepler, rms
from .tess import extract, measure

TIC = 367106469
LITERATURE = ROOT / "data/literature"


def prepare(folder):
    """Read the raw stamps with the original sky cut, retaining depths up to 80%."""
    o = forecasts().loc[TIC]
    raw = table("cohort-visits", DERIVED)
    frames = []
    for visit in raw[(raw.tic == TIC) & (raw.status == "used")].itertuples():
        info, data = extract(TIC, visit.sector, o)
        if data is None:
            raise ValueError("No active detector")
        f = data.flux[:, 0]
        good = np.isfinite(f) & (data.sky < info["sky_limit"])
        ratio = f / np.median(f[good])
        use = good & (ratio > 0.20) & (ratio < 1.25)
        if np.any(data.use[:, 0] & ~use):
            raise ValueError("Original selection is not nested")
        frames.append(
            pd.DataFrame(
                dict(
                    tic=TIC,
                    sector=visit.sector,
                    btjd=data.t[use],
                    flux=f[use],
                    in_original=data.use[use, 0],
                    exposure_day=data.dt,
                )
            )
        )
    write_csv(pd.concat(frames, ignore_index=True), folder / "hpaur-light.csv")


def delay(s, t, centred=True):
    """Irwin light-time delay in days. The constant depends on the zero point convention."""
    e = s.eccentricity
    E = kepler(2 * np.pi * (t - s.periastron_hjd) / s.outer_d, e)
    w = np.deg2rad(s.omega_deg)
    return s.axis_light_d * (
        (np.cos(E) - (0 if centred else e)) * np.sin(w) + np.sqrt(1 - e**2) * np.sin(E) * np.cos(w)
    )


def convention(s):
    d = table("hpaur-minima", LITERATURE)
    t = d.hjd.to_numpy()
    n = np.rint((t - s.epoch_hjd) / s.inner_d)
    base = s.epoch_hjd + n * s.inner_d
    d["cycle"] = n.astype(int)
    for name, centred in [("centred", True), ("focus", False)]:
        d[name + "_s"] = DAY * (t - base - delay(s, base, centred))
    return d


def symmetry(t, f, delta):
    """Compare fluxes on the two slopes of one well sampled eclipse without a shape fit."""
    outer = np.abs(t) > 0.064
    if min(-min(t), max(t)) < 0.071 or np.max(np.diff(t)) > 1.65 * delta or outer.sum() < 4:
        return None
    trend = np.polyfit(t[outer], f[outer], 1)
    y = f - np.polyval(trend, t)
    d = np.linspace(0.003, 0.054, 101)

    def cost(mid):
        return np.mean((np.interp(mid - d, t, y) - np.interp(mid + d, t, y)) ** 2)

    fit = minimize_scalar(cost, bounds=(-0.014, 0.014), method="bounded", options={"xatol": 1.0e-9})
    return fit.x if fit.success and abs(fit.x) < 0.01399 else None


def events(o):
    old = table("cohort-events", DERIVED)
    frames = [old[old.tic == TIC][["sector", "cycle", "btjd"]].copy().assign(method="original")]
    rec = []
    for sec, d in table("hpaur-light", DERIVED).groupby("sector"):
        t = d.btjd.to_numpy()
        y = d.flux.to_numpy()
        exp = d.exposure_day.iloc[0]
        for event, idx, _ in measure(o, t, y, exp):
            n = event["cycle"]
            rec.append(dict(sector=sec, cycle=n, btjd=event["btjd"], method="retained"))
            t0 = o.epoch_btjd + n * o.inner_days
            offset = symmetry((t[idx] - t0) / o.inner_days, y[idx], exp / o.inner_days)
            if offset is not None:
                rec.append(dict(sector=sec, cycle=n, btjd=t0 + offset * o.inner_days, method="symmetry"))
    frames.append(pd.DataFrame(rec))
    return pd.concat(frames, ignore_index=True)


def score(d, s, o):
    t = d.btjd.to_numpy()
    n = np.rint(2 * (t + BJD0 - s.epoch_hjd) / s.inner_d) / 2
    if np.any(n % 1 != d.cycle.to_numpy() % 1):
        raise ValueError("Mismatch between deep and shallow identifications")
    calc = s.epoch_hjd + n * s.inner_d
    output = d.copy()
    output["kind"] = np.where(n % 1 == 0, "deep", "shallow")
    output["published_cycle"] = n
    output["published_delay_s"] = DAY * delay(s, calc)
    for name, sign in [("linear", 0), ("published", 1), ("reversed", -1)]:
        predicted = bjd(calc + sign * delay(s, calc), o)
        output[name + "_s"] = DAY * (t - predicted)
    return output


def sensitivity(measured, s, o):
    """Vary one literature element at a time. The full covariance was not published here."""
    rows = []
    tests = [("hjd_tdb", 0, s)]
    for field, error in [
        ("epoch_hjd", "epoch_err_d"),
        ("inner_d", "inner_err_d"),
        ("outer_d", "outer_err_d"),
        ("periastron_hjd", "periastron_err_d"),
        ("omega_deg", "omega_err_deg"),
        ("eccentricity", "eccentricity_error"),
        ("axis_light_d", "axis_err_d"),
    ]:
        for sign in [-1, 1]:
            alt = s.copy()
            alt[field] += sign * s[error]
            tests.append((field, sign, alt))
    for (kind, sector), g in measured[measured.method == "retained"].groupby(["kind", "sector"]):
        n = g.published_cycle.to_numpy()
        for key, sign, a in tests:
            calc = a.epoch_hjd + n * a.inner_d
            at = calc + delay(a, calc)
            if key == "hjd_tdb":
                at = Time(at, format="jd", scale="tdb").utc.jd
            err = np.median((g.btjd.to_numpy() - bjd(at, o)) * DAY)
            rows.append(
                dict(
                    kind=kind,
                    sector=sector,
                    field=key,
                    change_sigma=sign,
                    median_error_s=err,
                    difference_s=err - g.published_s.median(),
                )
            )
    return pd.DataFrame(rows)


def run(folder):
    s = table("hpaur", LITERATURE).iloc[0]
    o = forecasts().loc[TIC]
    check = convention(s)
    print("Table 1 convention RMS in seconds", rms(check.centred_s), rms(check.focus_s))
    measured = score(events(o), s, o)
    key = ["method", "kind", "sector"]
    per = (
        measured.groupby(key)
        .agg(
            n=("cycle", "size"),
            delay_s=("published_delay_s", "median"),
            linear_s=("linear_s", "median"),
            published_s=("published_s", "median"),
            reversed_s=("reversed_s", "median"),
        )
        .reset_index()
    )
    summary = []
    for (method, kind), g in per.groupby(key[:2]):
        for name in ["linear", "published", "reversed"]:
            r = g[name + "_s"].to_numpy()
            summary.append(
                dict(
                    method=method,
                    kind=kind,
                    clock=name,
                    n=len(r),
                    events=g.n.sum(),
                    mean_s=np.mean(r),
                    rms_s=rms(r),
                    centred_rms_s=rms(r - np.mean(r)),
                )
            )
    summary_frame = pd.DataFrame(summary)
    print(per.round(1).to_string(index=False))
    print(summary_frame.round(1).to_string(index=False))
    common = measured.pivot(
        index=["sector", "kind", "cycle"], columns="method", values="published_s"
    ).reset_index()
    common["changed_s"] = common.retained - common.original
    common["asymmetry_s"] = common.symmetry - common.retained
    write_csv(check, folder / "hpaur-convention.csv")
    write_csv(measured, folder / "hpaur-events.csv")
    write_csv(per, folder / "hpaur-sectors.csv")
    write_csv(summary_frame, folder / "hpaur-clocks.csv")
    write_csv(common, folder / "hpaur-pairs.csv")
    write_csv(sensitivity(measured, s, o), folder / "hpaur-sensitivity.csv")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--prepare", action="store_true")
    p.add_argument("--out", type=Path)
    args = p.parse_args()
    if args.prepare:
        prepare(args.out or DERIVED)
    else:
        run(args.out or RESULTS)
