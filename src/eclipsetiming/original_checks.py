"""Time-block tests of the two velocity extractions for the star in the clip."""

import argparse
from pathlib import Path

import numpy as np
import pandas as pd
from astropy.timeseries import LombScargle
from scipy.optimize import minimize_scalar

from .core import BJD0, DAY, DERIVED, RESULTS, table, write_csv
from .orbit import orbit
from .original import EPOCH, HOURS, PERIOD, SOURCE, design

TYPES = ["constant", "fixed", "free", "half", "double", "plus", "minus", "wide"]


def blocks(t, n=6):
    return np.minimum(n - 1, np.floor(n * (t - np.min(t)) / np.ptp(t)).astype(int))


def sweep(t, y):
    """Two leading distinct spectral windows and powers. No eclipse times in the search."""
    gauge = LombScargle(t - np.mean(t), y)
    span = np.ptp(t)
    freq, score = gauge.autopower(
        minimum_frequency=0.1, maximum_frequency=10.0, samples_per_peak=20, method="fast"
    )
    maxima = np.where((score[1:-1] > score[:-2]) & (score[1:-1] >= score[2:]))[0] + 1
    best = []
    for j in maxima[np.argsort(-score[maxima])[:24]]:
        v = minimize_scalar(
            lambda x: -gauge.power(x, method="cython"),
            bounds=(freq[j - 1], freq[j + 1]),
            method="bounded",
            options={"xatol": 1.0e-12},
        )
        best.append((-v.fun, v.x))
    best.sort(reverse=True)
    power, f = best[0]
    p2, f2 = next((power2, ff) for power2, ff in best[1:] if abs(ff - f) > 1 / span)
    return dict(p_days=1 / f, power=power, next_days=1 / f2, next_power=p2)


def catalog():
    return table("cohort-orbits", DERIVED).set_index("source_id").loc[SOURCE]


def basis(t, z, velocity, kind):
    if kind == "constant":
        return np.ones((len(t), 1)), np.zeros(len(t))
    n = {"double": 0.5, "half": 2.0}.get(kind, 1.0)
    factor = {"plus": 1.0, "minus": -1.0}.get(kind, 0.0)
    # Reduce the phase only after applying the trial frequency. At 2P consecutive
    # eclipses differ by half a cycle, which would be lost by folding at P first.
    a = design(((t - factor * z / DAY - EPOCH) * n % PERIOD) * 24)
    if kind == "fixed":
        a = a[:, :2]
    if kind == "wide":
        a = np.column_stack([a, velocity])
    return a, factor * velocity


def predictions(t, y, z, velocity, train, kind):
    x, extra = basis(t, z, velocity, kind)
    b = np.linalg.lstsq(x[train], (y - extra)[train], rcond=None)[0]
    model = x @ b + extra
    crossing = np.arctan2(b[2], -b[1]) / (2 * np.pi) * HOURS * 60 if len(b) >= 3 else np.nan
    return model, dict(
        amplitude=np.linalg.norm(b[1:3]) if len(b) > 1 else np.nan,
        crossing_min=crossing,
        slow_scale=b[3] if len(b) == 4 else np.nan,
    )


def rvs(d):
    t = d.bjd_tdb.to_numpy()
    z, v = orbit(catalog(), t - BJD0)
    group = blocks(t)
    rows = []
    forecasts = []
    for label in ["v_catalog", "v_combined"]:
        y = d[label].to_numpy()
        for b in [-1, *np.unique(group)]:
            keep = group != b
            report = sweep(t[keep], y[keep])
            report.update(
                label=label,
                block=b,
                train=keep.sum(),
                test=(~keep).sum(),
                diff_s=(report["p_days"] - PERIOD) * DAY,
            )
            item = dict(
                label=label,
                block=b,
                transit_id=d.transit_id.to_numpy()[~keep],
                bjd_tdb=t[~keep],
                observed=y[~keep],
            )
            for kind in TYPES:
                yhat, params = predictions(t, y, z, v, keep, kind)
                for k, val in params.items():
                    if kind == "free" and k != "slow_scale" or kind == "wide" and k == "slow_scale":
                        report[k] = val
                item[kind] = yhat[~keep]
                select = ~keep if b >= 0 else keep
                report["rms_" + kind] = np.sqrt(np.mean((y - yhat)[select] ** 2))
            if b >= 0:
                forecasts.append(pd.DataFrame(item))
            rows.append(report)
    return pd.DataFrame(rows), pd.concat(forecasts, ignore_index=True)


def clock(data):
    # One offset, trend and optionally a freely scaled long orbit. Each sector has one vote.
    q = data.loc[data.phase.isin([0.0, 0.5])].copy()
    q["delay_s"], _ = orbit(catalog(), q.mid_bjd_tdb.to_numpy() - BJD0)
    q["offset_s"] = 60 * q.offset_min
    rows = []
    for stat in ["median", "mean"]:
        grouped = (
            q.groupby(["phase", "sector"])[["mid_bjd_tdb", "offset_s", "delay_s"]]
            .agg(stat)
            .reset_index()
        )
        for phase, w in grouped.groupby("phase"):
            t = (w.mid_bjd_tdb.to_numpy() - EPOCH) / PERIOD
            y = w.offset_s.to_numpy()
            z = w.delay_s.to_numpy()
            x = np.column_stack([np.ones_like(t), t - t.mean()])
            for b in [-1, *w.sector.tolist()]:
                keep = w.sector.to_numpy() != b
                for kind in ["linear", "plus", "minus", "wide"]:
                    fixed = {"plus": 1.0, "minus": -1.0}.get(kind, 0.0)
                    mat = np.column_stack([x, z]) if kind == "wide" else x
                    p = np.linalg.lstsq(mat[keep], (y - fixed * z)[keep], rcond=None)[0]
                    residual = y - mat @ p - fixed * z
                    score = ~keep if b >= 0 else keep
                    rows.append(
                        dict(
                            stat=stat,
                            phase=phase,
                            omitted=b,
                            kind=kind,
                            scale=p[2] if kind == "wide" else fixed,
                            rms_s=np.sqrt(np.mean(residual[score] ** 2)),
                            residual_s=residual[score][0] if b >= 0 else np.nan,
                            observed_s=y[score][0] if b >= 0 else np.nan,
                            delay_s=z[score][0] if b >= 0 else np.nan,
                        )
                    )
    return pd.DataFrame(rows)


def run(out):
    r, f = rvs(table("original-speeds", DERIVED))
    c = clock(table("original-dips", DERIVED))
    print(
        r[["label", "block", "test", "diff_s", "next_power", "rms_fixed", "rms_free", "crossing_min"]]
        .round(3)
        .to_string(index=False)
    )
    print(c[c.omitted >= 0].groupby(["phase", "stat", "kind"]).rms_s.median().unstack().round(2))
    write_csv(r, out / "original-blocks.csv")
    write_csv(f, out / "original-forecasts.csv")
    write_csv(c, out / "original-clock.csv")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out", type=Path, default=RESULTS)
    run(p.parse_args().out)
