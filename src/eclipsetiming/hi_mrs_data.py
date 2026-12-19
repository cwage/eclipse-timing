"""Check recorded LAMOST predictions against the DR12 exposure data and flags."""

import argparse
import hashlib
from pathlib import Path

import numpy as np
import pandas as pd
from astropy.io import fits
from astropy.time import Time

from .core import BJD0, DERIVED, RESULTS, cutout, table, targets, write_csv
from .hi_archive import save_arrays
from .hi_fetch import TIC
from .hi_mrs import FIELDS, catalog, headers, path_of
from .tess import extract

HASH = "7ea0414d0c13d9a1df0616f25eba45c18038a8eb70c17a0820e48d4834794eb4"
TYPES = ("b", "r", "br", "lasp")
RV_KEYS = [f"rv_{arm}{step}{ext}" for arm in TYPES for step in (0, 1) for ext in ("", "_err")]
FLAGS = ["rv_b_flag", "rv_r_flag", "rv_br_flag"]
FEATURES = ["moon_flg", "moon_angle"]
COLS = ["WAVELENGTH", "FLUX", "IVAR", "PIXMASK"]


def spectra(times):
    """Only individual exposures with sufficient signal. No visit averages."""
    result = {}
    for n, rows in times[times.signal].groupby("obsid"):
        path = path_of(n)
        head = headers(n, path.read_bytes())
        if not all(
            h["NAXIS2"] == 1
            and h["TFORM1"] == "4136E"
            and h["NORM"] == 0
            and all(int(h[f"TFORM{i}"][:-1]) == 4136 for i in range(1, 6))
            for h in head[3:]
        ):
            raise ValueError("Changed MRS spectrum shape or normalization")
        with fits.open(path) as hd:
            for row in rows.itertuples():
                for arm in "BR":
                    unit = hd[f"{arm}-{row.lmjm}"]
                    a = np.array([unit.data[key][0] for key in COLS], dtype="<f4")
                    if (
                        a.shape != (4, 4136)
                        or not np.isfinite(a).all()
                        or np.any(np.diff(a[0]) <= 0)
                        or np.any(a[2] < 0)
                        or not np.isin(a[3], [0, 1]).all()
                    ):
                        raise ValueError("Invalid or unexpected MRS data")
                    result[f"{arm}{row.lmjm}"] = a
    return result


def measurements(times):
    keys = RV_KEYS + FLAGS + FEATURES
    cat = catalog(keep=FIELDS + keys)
    rows = []
    for row in times.itertuples():
        pair = cat[cat.lmjm.eq(str(row.lmjm))]
        if len(pair) != 2 or set(pair.band) != {"B", "R"} or not pair.coadd.eq("0").all():
            raise ValueError("Unexpected LAMOST pairing")
        values = pair[keys].astype(float).replace(-9999.0, np.nan)
        if (values.nunique() > 1).any():
            raise ValueError("Contradictory measurements")
        entry = values.mean()
        if row.signal != bool(entry[RV_KEYS].notna().all()):
            raise ValueError("Unexpected velocity coverage")
        rows.append(dict(obsid=row.obsid, lmjm=row.lmjm, **entry.to_dict()))
    return pd.DataFrame(rows)


def overlap(times):
    """Audit actual sector 72 coverage using original, geocentric and retained clocks."""
    path = cutout(TIC, 72)
    h = fits.getheader(path, 2)
    if (h["NAXIS1"], h["NAXIS2"]) != (13, 13):
        raise ValueError("Unexpected TESS frame")
    info, d = extract(TIC, 72, targets().loc[TIC])
    if d is None:
        raise ValueError("Missing sector")
    with fits.open(path) as f:
        a = f[1].data
        t = Time(BJD0 + a["TIME"] - a["TIMECORR"].astype(float), format="jd", scale="tdb").utc
        valid = a["QUALITY"] == 0
    records = []
    for row in times[times.utc.str.startswith("2023-11")].itertuples():
        dt = (t - Time(row.utc)).sec
        inside = abs(dt) < row.seconds / 2
        good = inside[valid]
        kept = d.use[:, 0]
        records.append(
            dict(
                lmjm=row.lmjm,
                utc=row.utc,
                raw=int(inside.sum()),
                quality_zero=good.sum(),
                kept=(kept & good).sum(),
                nearest_utc_min=np.min(abs(dt)) / 60,
                nearest_used_utc_min=np.min(abs(dt[valid][kept])) / 60,
                sky_limit=info["sky_limit"],
                min_sky=d.sky[good].min() if good.any() else np.nan,
                max_sky=d.sky[good].max() if good.any() else np.nan,
            )
        )
    return pd.DataFrame(records)


def prepare():
    times = table("hi-mrs-times", DERIVED)
    write_csv(measurements(times), DERIVED / "hi-mrs-data.csv")
    write_csv(overlap(times), DERIVED / "hi-mrs-overlap.csv")
    save_arrays(DERIVED / "hi-mrs-spectra.npz", **spectra(times))


def predictions(root=RESULTS):
    if hashlib.sha256((root / "hi-mrs-predictions.csv").read_bytes()).hexdigest() != HASH:
        raise ValueError("Spectroscopic predictions changed")
    return table("hi-mrs-predictions", root)


def join_inputs(pred):
    times = table("hi-mrs-times", DERIVED)
    measurements = table("hi-mrs-data", DERIVED)
    cols = ["obsid", "lmjm"]
    obs = times.merge(measurements, on=cols, validate="one_to_one")
    if len(obs) != len(times) or not obs.signal.eq(obs.rv_br1.notna()).all():
        raise ValueError("Missing individual measurements")
    fields = obs.columns.difference(pred.columns).tolist()
    out = pred.merge(obs[cols + fields], on=cols, validate="many_to_one")
    if len(out) != len(pred):
        raise ValueError("Missing predictions")
    for arm in TYPES:
        out[arm + "_residual_kms"] = out[f"rv_{arm}1"] - out.helio_mean_kms
    return out


def grouped(frame):
    for (model, midpoint, obsid), group in frame[frame.signal].groupby(["model", "midpoint", "obsid"]):
        g = group.sort_values("lmjm")
        pred = g.helio_mean_kms
        result = dict(
            model=model,
            midpoint=midpoint,
            obsid=obsid,
            utc=g.utc.iloc[0][:10],
            n=len(g),
            fibre_flags=(g["mask"] != 0).sum(),
            exp_kms=pred.mean(),
            change_kms=pred.iloc[-1] - pred.iloc[0],
            max_arm_difference_kms=(g.rv_b1 - g.rv_r1).abs().max(),
        )
        for arm in TYPES:
            val = g[f"rv_{arm}1"]
            result[arm + "_kms"] = val.mean()
            result[arm + "_residual_kms"] = (val - pred).mean()
            result[arm + "_change_kms"] = val.iloc[-1] - val.iloc[0]
        yield result


def run(out):
    merged = join_inputs(predictions())
    use = merged.query("signal and midpoint=='lmjm' and model=='pipeline'")
    write_csv(use, out / "hi-mrs-exposures.csv")
    nights = pd.DataFrame(grouped(merged))
    write_csv(nights, out / "hi-mrs-visits.csv")
    core = nights.query("midpoint=='lmjm' and model in ['pipeline','linear']")
    select = [
        "model",
        "utc",
        "n",
        "exp_kms",
        "br_kms",
        "br_residual_kms",
        "change_kms",
        "br_change_kms",
        "lasp_change_kms",
    ]
    print(core[select].round(2).to_string(index=False))
    for name, g in core.groupby("model"):
        print(
            name,
            {arm: round(float(np.sqrt(np.mean(g[arm + "_residual_kms"] ** 2))), 2) for arm in TYPES},
        )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--prepare", action="store_true")
    p.add_argument("--out", type=Path, default=RESULTS)
    args = p.parse_args()
    if args.prepare:
        prepare()
    else:
        run(args.out)
