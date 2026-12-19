"""Predict the short-term K2 changes using only brightness measured outside eclipse."""

import argparse
from pathlib import Path

import numpy as np
import pandas as pd

from .core import DAY, RESULTS, table, targets, write_csv
from .hi_fetch import TIC
from .hi_k2 import read
from .hi_k2_position import centre, motion_design
from .hi_wave import association, sources, valid
from .orbit import rms, solve
from .tess import profile, windows

MODELS = {
    "offset": [],
    "time": ["date"],
    "pointing": ["roll", "cross"],
    "sampling": ["sin", "cos"],
    "instrument": ["date", "roll", "cross", "sin", "cos"],
}
SLOPE = "slope_pct_hour"


def training(cycles, test, gap):
    """The two orbits next to the test set can share a region of changing activity."""
    return np.min(abs(cycles[:, None] - cycles[test]), axis=1) > gap


def predictions(data, folds, gap):
    d = data.copy()
    y = d.error_s.to_numpy()
    n = d.cycle.to_numpy()
    d["date"] = (n - n.mean()) / len(n)
    d["sin"] = np.sin(2 * np.pi * d.sampling)
    d["cos"] = np.cos(2 * np.pi * d.sampling)
    output = d[["cycle", "observed_s", "predicted_s", "slope_pct_hour", "exposures"]].copy()
    groups = np.array_split(np.arange(len(d)), folds)
    for j, test in enumerate(groups):
        mask = training(n, test, gap)
        for name, terms in MODELS.items():
            if d.roll.isna().all() and "roll" in terms:
                continue
            for symbol, cols in [("", terms), ("_wave", [*terms, SLOPE])]:
                x = np.column_stack([np.ones(len(d)), *[d[k].to_numpy() for k in cols]])
                if mask.sum() <= x.shape[1]:
                    raise ValueError("Insufficient training events")
                beta = solve(x[mask], y[mask])
                output.loc[test, name + symbol] = d.predicted_s.to_numpy()[test] + x[test] @ beta
        output.loc[test, "group"] = j
        output.loc[test, "train"] = mask.sum()
    return output


def exposure_loss(o, events, models, t, flux, dt):
    y = flux / np.median(flux) - 1
    rows = []
    a0 = events.set_index("cycle")
    for k, i, x in windows(o, t):
        if k not in a0.index:
            continue
        row = a0.loc[k]
        if len(i) != row.exposures:
            raise ValueError("Changed local timing mask")
        phase = row[models].to_numpy(dtype=float) / (o.inner_days * DAY)
        pulses = profile(x[:, None] - phase[None], o.sigma_phase, dt / o.inner_days)
        h = np.polynomial.polynomial.polyvander(x / 0.1, 2)
        v = pulses - h @ solve(h, pulses)
        u = y[i] - h @ solve(h, y[i])
        depth = np.maximum(-(v.T @ u) / np.sum(v * v, axis=0), 0)
        loss = np.sum((u[:, None] + v * depth) ** 2, axis=0)
        rows.append(dict(cycle=k, **{m + "_sse": v for m, v in zip(models, loss, strict=True)}))
    if len(rows) != len(events):
        raise ValueError("Dropped prediction")
    return events.merge(pd.DataFrame(rows), on="cycle", validate="one_to_one")


def comparison(o, s, origin, folds, gap):
    method, t, flux, dt, _, _ = origin
    pred = predictions(s, folds, gap)
    names = [c for c in MODELS if c in pred]
    fit = exposure_loss(o, pred, [k + v for k in names for v in ("", "_wave")], t, flux, dt)
    output = []
    subsets = [("run", fit)]
    if folds == 2:
        subsets.extend([("earlier", fit[fit.group == 0]), ("later", fit[fit.group == 1])])
    for label, d in subsets:
        for name in names:
            base = d.observed_s - d[name]
            extra = d.observed_s - d[name + "_wave"]
            change = (base**2 - extra**2).groupby(d.group).sum()
            a = d[name + "_sse"]
            b = d[name + "_wave_sse"]
            output.append(
                dict(
                    method=method,
                    folds=folds,
                    gap=gap,
                    subset=label,
                    comparison=name,
                    n=len(d),
                    exposures=d.exposures.sum(),
                    before_s=rms(base),
                    after_s=rms(extra),
                    blocks_better=sum(change > 0),
                    median_before_s=np.median(abs(base)),
                    median_after_s=np.median(abs(extra)),
                    flux_before_ppm=1e6 * np.sqrt(a.sum() / d.exposures.sum()),
                    flux_after_ppm=1e6 * np.sqrt(b.sum() / d.exposures.sum()),
                    flux_better=sum(b < a),
                    flux_blocks_better=sum((a - b).groupby(d.group).sum() > 0),
                )
            )
    return pd.DataFrame(output), fit.assign(method=method, folds=folds, gap=gap)


def differenced(t, beta):
    x = t[SLOPE].to_numpy()
    y = t.error_s.to_numpy()
    at = t.cycle.to_numpy()
    mask = np.diff(at) == 1
    dx, dy = np.diff(x)[mask], np.diff(y)[mask]
    # This is an intercept-free comparison using the slope from the K2 data.
    z = y - beta * x
    h = np.column_stack((np.ones(len(t)), at - at.mean()))
    x0 = x - h @ solve(h, x)
    y0 = y - h @ solve(h, y)
    return dict(
        n=len(t),
        slope=beta,
        rank=association(x, y),
        without_linear=association(x0, y0),
        scatter_before_s=np.std(y),
        scatter_after_s=np.std(z),
        pairs=len(dx),
        step_rank=association(dx, dy),
        step_before_s=rms(dy),
        step_after_s=rms(dy - beta * dx),
        median_before_s=np.median(y),
        median_after_s=np.median(z),
    )


def location(o):
    """Use the centroid response to a change in total light outside both eclipses."""
    d = read()
    q = (d["t"] - o.epoch_btjd) / o.inner_days
    orbit = np.floor(q)
    outside = abs(q - 0.5 * np.rint(2 * q)) >= 0.07
    out = []
    for key in ("mask", "allpix"):
        flux = d["pixels"][:, d[key]].astype(float).sum(1)
        xy = centre(d, d[key]) - d["motion"]
        for degree in (2, 4, 6):
            roll = motion_design(d["motion"], degree)
            for section in ("all", "first", "second"):
                use = outside.copy()
                middle = (d["t"].min() + d["t"].max()) / 2
                if section != "all":
                    use &= (d["t"] < middle) if section == "first" else (d["t"] >= middle)
                light = flux[use] / np.median(flux[use])
                # For measured light F and varying light at r, centroid moves as
                # (r - reference) * (1 - F_ref/F). Remove per-orbit offsets too.
                m = orbit[use]
                local = m[:, None] == np.unique(m)[None, :]
                matrix = np.column_stack([1 - 1 / light, roll[use], local])
                b = solve(matrix, xy[use])
                residual = xy[use] - matrix @ b
                shift = b[0]
                out.append(
                    dict(
                        aperture=key,
                        degree=degree,
                        section=section,
                        n=len(m),
                        orbits=local.shape[1],
                        dx_pix=shift[0],
                        dy_pix=shift[1],
                        distance_pix=np.linalg.norm(shift),
                        scatter_pix=np.sqrt(np.mean(np.sum(residual**2, axis=1))),
                    )
                )
    return pd.DataFrame(out)


def run(folder):
    o = targets().loc[TIC]
    d = table("hi-wave-measurements", RESULTS)
    ref = d[(d.method == "sap") & (d.harmonics == 3) & (d.phase == 0)]
    beta = np.polyfit(ref[SLOPE], ref.error_s, 1)[0]
    forecasts = []
    checks = []
    pairs = []
    for origin in sources(o):
        method = origin[0]
        t = valid(d[(d.method == method) & (d.harmonics == 3) & (d.phase == 0)]).reset_index(drop=True)
        pairs.append(dict(method=method, **differenced(t, beta)))
        for folds, gap in [(6, 0), (6, 2), (2, 2)] if method in ("sap", "roll") else [(6, 0), (6, 2)]:
            summary, events = comparison(o, t, origin, folds, gap)
            checks.append(summary)
            forecasts.append(events)
    results = pd.concat(checks, ignore_index=True)
    for key, df in [
        ("cv", results),
        ("forecasts", pd.concat(forecasts, ignore_index=True)),
        ("steps", pd.DataFrame(pairs)),
        ("source", location(o)),
    ]:
        write_csv(df, folder / ("hi-wave-" + key + ".csv"))
    print(
        results.query("method=='sap' and gap==2 and (folds==6 or comparison=='offset')")
        .round(2)
        .to_string(index=False)
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out", type=Path, default=RESULTS)
    run(p.parse_args().out)
