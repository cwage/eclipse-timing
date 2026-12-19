"""Compare timing information in the broad wave with smooth predictions from dates alone."""

import argparse
from pathlib import Path

import numpy as np
import pandas as pd

from .core import RESULTS, table, targets, write_csv
from .hi_fetch import TIC
from .hi_k2 import read
from .hi_wave import association, sources, valid
from .hi_wave_validation import exposure_loss, training
from .orbit import rms

K2_PEAKS = (145226, 145409, 146705, 147951, 148914)
LENGTHS = (7.0, 3.0, 14.0, 28.0)
RATIOS = (0.5, 0.25, 1.0)
COMPARE = ["smooth", "smooth_slope", "local", "local_slope"]


def covar(n, scale):
    r = np.abs(np.subtract.outer(n, n)) * np.sqrt(3) / scale
    return (1 + r) * np.exp(-r)


def forecast(n, x, y, mask, test, scale, ratio):
    """Fit a mean with correlated residuals and estimate their conditional expectation."""
    train = n[mask]
    unobserved = n[test]
    b = y[mask]
    C = covar(n, scale)
    K = C[mask][:, mask] + ratio**2 * np.eye(mask.sum())
    cross = C[test][:, mask]
    out = {}
    for label, h in [("", np.ones((len(n), 1))), ("_slope", np.column_stack([np.ones(len(n)), x]))]:
        a = h[mask]
        # GLS fit, then condition on the observed departures from the fitted mean.
        w = np.linalg.solve(K, a)
        theta = np.linalg.solve(w.T @ a, w.T @ b)
        resid = b - a @ theta
        out["smooth" + label] = h[test] @ theta + cross @ np.linalg.solve(K, resid)
        phi = np.linalg.lstsq(a, b, rcond=None)[0]
        out["local" + label] = h[test] @ phi + np.interp(unobserved, train, b - a @ phi)
        if label:
            out["smooth_coefficient"] = theta[1]
            out["local_coefficient"] = phi[1]
    return out


def split(d, folds, gap, scale, ratio):
    n = d.cycle.to_numpy()
    x = d.slope_pct_hour.to_numpy()
    y = d.error_s.to_numpy()
    if not np.all(np.diff(n) > 0):
        raise ValueError("Repeated cycles")
    out = []
    for block, test in enumerate(np.array_split(np.arange(len(n)), folds)):
        mask = training(n, test, gap)
        if mask.sum() < 4:
            raise ValueError("Insufficient independent training data")
        pred = forecast(n, x, y, mask, test, scale, ratio)
        nearest = abs(n[test, None] - n[mask]).min(axis=1)
        extrapolated = (x[test] < min(x[mask])) | (x[test] > max(x[mask]))
        interior = (n[test] > min(n[mask])) & (n[test] < max(n[mask]))
        df = d.iloc[test][
            ["cycle", "observed_s", "predicted_s", "error_s", "slope_pct_hour", "exposures"]
        ].copy()
        for key in COMPARE:
            df[key] = df.predicted_s.to_numpy() + pred[key]
        out.append(
            df.assign(
                group=block,
                interior=interior,
                extrapolate=extrapolated,
                smooth_coefficient=pred["smooth_coefficient"],
                local_coefficient=pred["local_coefficient"],
                closest=nearest,
                training=mask.sum(),
            )
        )
    return pd.concat(out, ignore_index=True)


def uncontaminated(d, period, times):
    delta = times[None, :] - d.btjd.to_numpy()[:, None]
    return ~((delta + 4 / 24 >= -0.39 * period) & (delta - 1 / 24 <= 0.39 * period)).any(axis=1)


def scores(data, tag, include_linear):
    methods = ("smooth", "local") if include_linear else ("smooth",)
    for base in methods:
        adj = base + "_slope"
        for region, df in [
            ("all", data),
            ("bracketed", data[data.interior]),
            ("ends", data[~data.interior]),
        ]:
            if len(df) == 0:
                continue
            error = df.observed_s - df[base]
            err2 = df.observed_s - df[adj]
            gain = error**2 - err2**2
            f1 = df[base + "_sse"]
            f2 = df[adj + "_sse"]
            flux_change = f1 - f2
            yield dict(
                **tag,
                predictor=base,
                subset=region,
                n=len(df),
                blocks=df.group.nunique(),
                before_s=rms(error),
                after_s=rms(err2),
                median_before_s=np.median(abs(error)),
                median_after_s=np.median(abs(err2)),
                better=(gain > 0).sum(),
                blocks_better=(gain.groupby(df.group).sum() > 0).sum(),
                exposures=df.exposures.sum(),
                before_ppm=1e6 * np.sqrt(f1.sum() / df.exposures.sum()),
                after_ppm=1e6 * np.sqrt(f2.sum() / df.exposures.sum()),
                flux_better=(flux_change > 0).sum(),
                flux_blocks_better=(flux_change.groupby(df.group).sum() > 0).sum(),
                outside=df.extrapolate.sum(),
                median_coefficient=df[base + "_coefficient"].median(),
                rank=association(df.slope_pct_hour, df.error_s),
            )


def run(folder):
    o = targets().loc[TIC]
    data = read()
    at = data["t"][np.isin(data["cadenceno"], K2_PEAKS)]
    if len(at) != len(K2_PEAKS):
        raise ValueError("Missing selected events")
    frame = table("hi-wave-measurements", RESULTS)
    collected = []
    rows = []
    for method, t, flux, dt, _, _ in sources(o):
        if method not in ("sap", "roll"):
            continue
        d = valid(frame[(frame.phase == 0) & (frame.method == method) & (frame.harmonics == 3)])
        use = uncontaminated(d, o.inner_days, at)
        for sample, take in [("all", d), ("exclude", d[use])]:
            s = take.reset_index(drop=True)
            plans = [(6, 2, length, ratio) for length in LENGTHS for ratio in RATIOS]
            plans.extend([(6, 0, 7.0, 0.5), (len(s), 2, 7.0, 0.5), (len(s), 0, 7.0, 0.5)])
            for folds, gap, scale, ratio in plans:
                tag = dict(method=method, sample=sample, folds=folds, gap=gap, scale=scale, ratio=ratio)
                tests = split(s, folds, gap, scale, ratio)
                held = exposure_loss(o, tests, COMPARE, t, flux, dt)
                collected.append(held.assign(**tag))
                rows.extend(scores(held, tag, scale == 7 and ratio == 0.5))
    summary = pd.DataFrame(rows)
    items = pd.concat(collected, ignore_index=True)
    main = summary.query("method=='sap' and scale==7 and ratio==0.5 and folds==6 and gap==2")
    print(
        main[
            [
                "sample",
                "predictor",
                "subset",
                "n",
                "before_s",
                "after_s",
                "blocks_better",
                "before_ppm",
                "after_ppm",
                "rank",
            ]
        ]
        .round(2)
        .to_string(index=False)
    )
    write_csv(summary, folder / "hi-wave-dates.csv")
    write_csv(items, folder / "hi-wave-held.csv")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out", type=Path, default=RESULTS)
    run(p.parse_args().out)
