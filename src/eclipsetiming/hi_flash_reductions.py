"""TESS processing, flag and pointing checks on all four bright exposures."""

import argparse
from pathlib import Path

import numpy as np
import pandas as pd
from astropy.io import fits

from .core import DAY, DERIVED, RAW, RESULTS, table, targets, write_csv
from .hi_archive import save_arrays
from .hi_fetch import TIC
from .hi_flash_tess import window
from .hi_flash_tess_data import PEAKS
from .hi_wave import robust

COLUMNS = (
    "TIME",
    "CADENCENO",
    "QUALITY",
    "SAP_FLUX",
    "PDCSAP_FLUX",
    "SAP_BKG",
    "POS_CORR1",
    "POS_CORR2",
    "MOM_CENTR1",
    "MOM_CENTR2",
)


def prepare():
    items = table("pipeline-index", DERIVED)
    products = {}
    for k in PEAKS:
        key = items[(items.tic == TIC) & (items.sector == k) & (items.kind == "ffi")].key.item()
        with fits.open(RAW / Path(key).name) as f:
            head = f[0].header
            if (head["TICID"], head["SECTOR"]) != (TIC, k) or f[1].header["TIMEPIXR"] != 0.5:
                raise ValueError("TESS-SPOC file mismatch")
            d = f[1].data
            use = np.isfinite(d["TIME"])
            data = np.column_stack([d[name][use] for name in COLUMNS]).astype(float)
            products[f"s{k}"] = data
            with np.load(DERIVED / "pipeline.npz") as z:
                if not np.array_equal(
                    data[data[:, 2] == 0][:, [0, 3, 4]], z[f"t{TIC}_s{k}_ffi"], equal_nan=True
                ):
                    raise ValueError("TESS-SPOC measurements differ")
    save_arrays(DERIVED / "hi-flash-spoc.npz", **products)


def match(measured, wanted, tolerance=0.02):
    if not np.all(np.diff(measured) > 0):
        raise ValueError("Irregular order")
    b = np.clip(np.searchsorted(measured, wanted), 1, len(measured) - 1)
    a = b - 1
    index = np.where(abs(measured[a] - wanted) < abs(measured[b] - wanted), a, b)
    err = (measured[index] - wanted) * DAY
    if np.max(abs(err)) > tolerance or np.unique(index).size != len(wanted):
        raise ValueError(("Exposure mismatch", np.max(abs(err))))
    return index, err


def products(k):
    with np.load(DERIVED / "curves.npz") as z:
        times, flux, _, correction = z[f"t{TIC}_s{k}"].T
    with np.load(DERIVED / "hi-flash-spoc.npz") as z:
        t, ids, flags, sap, pdc, bg, x, y, cx, cy = z[f"s{k}"].T
    use, err = match(t, times)
    indices = table("cohort-index", DERIVED)
    obs = indices[(indices.sector == k) & (indices.tic == TIC)].obsid.item()
    with np.load(DERIVED / "cohort-light.npz") as z:
        tars = z[f"o{obs}"]
    base = pd.DataFrame(
        dict(
            btjd=times,
            raw_tag=times - correction / DAY,
            cadence=ids[use].astype(int),
            quality=flags[use].astype(int),
            custom=flux,
            sap=sap[use],
            pdc=pdc[use],
            sky=bg[use],
            x=x[use],
            y=y[use],
            cx=cx[use],
            cy=cy[use],
            spoc_s=err,
        )
    )
    if k == 72:
        with np.load(DERIVED / "qlp.npz") as z:
            q = z[f"t{TIC}_s{k}"]
        i, delta = match(q[:, 4], times)
        if not np.array_equal(base.cadence, q[i, 0]) or abs(delta).max() > 1e-4:
            raise ValueError("Unexpected QLP match")
        base["qlp"] = np.where(q[i, 5], q[i, 6], np.nan)
        base["det"] = np.where(q[i, 5], q[i, 7], np.nan)
    return base, tars


def movement(d, o, peaks, dt):
    """Estimate the sensitivity to pointing from small changes between adjacent exposures."""
    t = d.btjd.to_numpy()
    phase = (t - o.epoch_btjd) / o.inner_days
    ok = (abs(phase - 0.5 * np.rint(phase * 2)) > 0.065) & (d.quality.to_numpy() == 0)
    for j in peaks:
        ok &= abs(t - t[j]) > 0.2
    values = d[["x", "y", "custom", "sap", "pdc"]].to_numpy()
    ok &= np.isfinite(values).all(axis=1)
    select = ok[:-1] & ok[1:] & (np.diff(t) * DAY < dt * 1.25)
    pos = np.diff(values[:, :2], axis=0)
    length = np.linalg.norm(pos, axis=1)
    steps = pos[select]
    model = np.column_stack([np.ones(select.sum()), steps, steps**2, steps[:, 0] * steps[:, 1]])
    beta = {}
    for i, label in enumerate(["custom", "sap", "pdc"]):
        change = (values[1:, 2 + i] / values[:-1, 2 + i] - 1) * 100
        beta[label] = robust(model, change[select])[1:]
    return length[select], beta


def motion_change(d, params):
    diff = np.diff(d[["x", "y"]].to_numpy(), axis=0)
    weights = np.column_stack([diff, diff**2, diff[:, 0] * diff[:, 1]])
    return np.r_[0.0, np.cumsum(weights @ params)]


def result(g, core, steps, y, drop):
    valid = (g.quality.to_numpy() == 0) if drop else np.ones(len(steps), dtype=bool)
    if not np.isfinite(y[valid]).all():
        raise ValueError("Bad photometry")
    n = abs(steps[0]) // 6
    side = ((steps <= -2 * n) | (steps >= 7 * n)) & valid
    beta = np.polynomial.polynomial.polyfit(steps[side], y[side], 1)
    frac = 100 * (y / np.polynomial.polynomial.polyval(steps, beta) - 1)
    begin = np.flatnonzero(steps == 0).item()
    if not valid[begin]:
        raise ValueError("The chosen peak has a quality flag")
    return dict(
        peak_pct=frac[begin],
        core_pct=frac[core & valid].mean(),
        n=sum(core & valid),
        peak_frame=g.cadence.iloc[begin],
        nside=side.sum(),
        largest_pct=np.max(frac[core & valid]),
    )


def check(folder):
    rows = []
    pointing = []
    series = []
    for k, peaks in PEAKS.items():
        data, tars = products(k)
        dt = round(np.median(np.diff(data.btjd)) * DAY)
        steps, core, _ = window(dt)
        start = np.flatnonzero(steps == 0).item()
        reference, beta = movement(data, targets().loc[TIC], peaks, dt)
        for j in peaks:
            d = data.iloc[j + steps].copy()
            d["sector"] = k
            d["idx"] = j
            d["relative"] = steps
            index, err = match(tars[:, 0], d.raw_tag.to_numpy())
            d["tars"] = tars[index, 1]
            d["tars_tag_s"] = err
            d["tars_btjd_s"] = (tars[index, 0] - d.btjd.to_numpy()) * DAY
            length = np.hypot(d.x.diff(), d.y.diff()).to_numpy()
            d["motion"] = length
            if not np.isfinite(length[1:]).all():
                raise ValueError("Missing pointing data")
            for key in ["custom", "sap", "pdc", "tars", "qlp", "det"]:
                if key not in d:
                    continue
                y = d[key].to_numpy()
                quality = d.quality.to_numpy()
                if not np.any(quality) or key in ("custom", "tars", "qlp", "det"):
                    rows.append(
                        dict(
                            sector=k,
                            idx=j,
                            source=key,
                            selection="available",
                            **result(d, core, steps, y, False),
                        )
                    )
                if quality.any():
                    rows.append(
                        dict(
                            sector=k,
                            idx=j,
                            source=key,
                            selection="unflagged",
                            **result(d, core, steps, y, True),
                        )
                    )
                if key not in beta:
                    continue
                change = motion_change(d, beta[key])
                # Remove the predicted accumulated pointing effect from this small window.
                adjusted = y / (1 + change / 100)
                r = result(d, core, steps, adjusted, True)
                raw = result(d, core, steps, y, True)
                d[f"estimated_{key}_pct"] = change - change[start - 2]
                pointing.append(
                    dict(
                        sector=k,
                        idx=j,
                        source=key,
                        quiet_steps=len(reference),
                        at_peak=length[start],
                        up_to_peak=length[start - 1 : start + 1].max(),
                        motion_pctile=100 * np.mean(reference <= length[start - 1 : start + 1].max()),
                        max_core=length[core].max(),
                        p95=np.quantile(reference, 0.95),
                        peak_pct=raw["peak_pct"],
                        corrected_pct=r["peak_pct"],
                        change_pct=r["peak_pct"] - raw["peak_pct"],
                        shift_two_steps_pct=change[start] - change[start - 2],
                        mean_pct=raw["core_pct"],
                        corrected_mean_pct=r["core_pct"],
                    )
                )
            series.append(d)
    tests = pd.DataFrame(rows)
    point = pd.DataFrame(pointing)
    exposures = pd.concat(series, ignore_index=True)
    print(
        tests.pivot(index=["sector", "idx", "selection"], columns="source", values="peak_pct")
        .round(3)
        .to_string()
    )
    print(point[point.source == "custom"].round(5).to_string(index=False))
    for name, frame in (("reductions", tests), ("pointing", point), ("frames", exposures)):
        write_csv(frame, folder / f"hi-flash-tess-{name}.csv")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--prepare", action="store_true")
    p.add_argument("--out", type=Path, default=RESULTS)
    args = p.parse_args()
    if args.prepare:
        prepare()
    else:
        check(args.out)
