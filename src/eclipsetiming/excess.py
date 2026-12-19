"""Search for departures from the repeating light curve of TIC 364112579 in the eight 200 s visits."""

import argparse
from pathlib import Path

import numpy as np
import pandas as pd

from .core import DAY, DERIVED, RESULTS, table, write_csv
from .orbit import design, orbit, solve
from .roberts import TIC
from .velocity_clock import score, stars

CYCLE = 1589.5
SAMPLE = 200.0 / DAY


def model(folder=RESULTS):
    o = stars().loc[TIC]
    v = table("velocity-timing", folder)
    scale = v.loc[(v.tic == TIC) & (v.kind == "deep"), "scale"].item()
    early = table("crosscheck-sectors", folder)
    early = early[
        (early["sample"] == "all")
        & (early.source == "late_only")
        & (early.kind == "shallow")
        & (early.sector < 100)
    ]
    x = design(o, early.cycle)
    beta = solve(x[:, :2], early.offset.to_numpy() - scale * x[:, 2])
    return o, scale, beta


def turns(t, m):
    o, scale, b = m
    delay = scale * orbit(o, t)[0]
    return (t - o.epoch_btjd - (b[0] + delay) / DAY) / (o.inner_days + b[1] / DAY)


def predict(n, m):
    o, scale, b = m
    est = o.epoch_btjd + np.asarray(n) * o.inner_days
    delay = scale * orbit(o, est)[0]
    return est + (b[0] + b[1] * np.asarray(n) + delay) / DAY


def other_cycles(q, dt, ids):
    """Interpolation indices in other observed orbits. No extrapolation or interpolation across gaps."""
    n = int(np.ceil(np.ptp(q)))
    offset = np.r_[np.arange(-n, 0), np.arange(1, n + 1)]
    target = q[ids, None] + offset
    right = np.clip(np.searchsorted(q, target), 1, len(q) - 1)
    left = right - 1
    span = q[right] - q[left]
    frac = (target - q[left]) / span
    ok = (frac >= 0) & (frac <= 1) & (span < 1.5 * dt)
    return left, frac, ok


def reference(y, plan):
    """Typical flux at this phase over the other orbits. Also works for selected 13 x 13 stamps."""
    left, frac, ok = plan
    vals = y[left + 1] - y[left]
    if y.ndim == 1:
        z = y[left] + frac * vals
    else:
        z = y[left] + frac[:, :, None, None] * vals
    z[~ok] = np.nan
    if ok.sum(axis=1).min() < 6:
        raise ValueError("Insufficient comparison orbits")
    return np.nanmedian(z, axis=1)


def in_visit(t, y, m):
    q = turns(t, m)
    step = np.median(np.diff(q))
    predicted = reference(y, other_cycles(q, step, np.arange(len(t))))
    return q, 1.0e3 * (y - predicted) / np.median(y)


def filter_visit(t, residual, half):
    """Symmetric local background and median of 3, 7 or 13 consecutive exposures."""
    # Demand complete support for the central feature and the two local comparison windows.
    ids = np.arange(30, len(t) - 30)
    good = t[ids + 30] - t[ids - 30] < 60.5 * SAMPLE
    ids = ids[good]
    center = np.median(residual[ids[:, None] + np.arange(-half, half + 1)], axis=1)
    side = np.arange(13, 31)
    baseline = np.mean(
        [np.median(residual[ids[:, None] + sign * side], axis=1) for sign in (-1, 1)], axis=0
    )
    delta = center - baseline
    dev = 1.4826 * np.median(abs(delta - np.median(delta)))
    return ids, delta, dev


def rank_sector(sec, t, y, m):
    phase, res = in_visit(t, y, m)
    rows = []
    info = []
    for half in [1, 3, 6]:
        ids, delta, dev = filter_visit(t, res, half)
        idx = phase[ids]
        target = (idx > CYCLE) & (idx < CYCLE + 40.0 / 1440 / m[0].inner_days)
        peak = np.max(delta[target]) if target.any() else np.nan
        columns = dict(
            tic=TIC,
            sector=sec,
            width=2 * half + 1,
            n=len(t),
            scored=len(ids),
            scatter_ppt=dev,
            target_ppt=peak,
            target_score=peak / dev,
        )
        info.append(
            columns | dict(p99_ppt=np.percentile(delta, 99), low_ppt=delta.min(), high_ppt=delta.max())
        )
        for sign in (1, -1):
            order = np.argsort(-sign * delta)
            selected: list[int] = []
            for i in order:
                k = ids[i]
                if not any(abs(t[k] - t[j]) < 100 / 1440 for j in selected):
                    selected.append(k)
                    rows.append(
                        dict(
                            tic=TIC,
                            sector=sec,
                            width=2 * half + 1,
                            sign=sign,
                            rank=len(selected),
                            btjd=t[k],
                            cycle=phase[k],
                            phase=phase[k] % 1,
                            excess_ppt=delta[i],
                            score=sign * delta[i] / dev,
                        )
                    )
                if len(selected) >= 5:
                    break
    return rows, info


def influence(folder, m):
    o, a, _ = m
    e = table("crosscheck-events", folder)
    rows = []
    for name in ["late_only", "retimed_det", "pixels"]:
        all_obs = e[(e["mode"] == name) & (e.cycle % 1 == 0.5)]
        event = all_obs[all_obs.cycle == CYCLE].iloc[0]
        for delete in (False, True):
            frame = all_obs if not delete else all_obs[all_obs.cycle != CYCLE]
            row, detail = score(o, frame, a, name, True)
            d = detail[detail.sector == 100].iloc[0]
            rows.append(
                row
                | dict(
                    omit=delete,
                    sector=100,
                    sector_median_s=d.offset,
                    sector_error_s=d.gaia_error_s,
                    event_s=event.offset_s,
                    event_error_s=event.offset_s - d.offset + d.gaia_error_s,
                )
            )
    return pd.DataFrame(rows)


def analyze(folder):
    m = model(folder)
    visits = table("cohort-visits", DERIVED)
    chosen = visits[(visits.tic == TIC) & (visits.cadence_s == 200)]
    peaks = []
    summary = []
    with np.load(DERIVED / "cohort-pixels.npz", allow_pickle=False) as series:
        for r in chosen.itertuples():
            t, f, _ = series[f"t{TIC}_s{r.sector}_series"].T
            a, b = rank_sector(r.sector, t, f, m)
            peaks.extend(a)
            summary.extend(b)
    scores = pd.DataFrame(peaks)
    change = influence(folder, m)
    print(pd.DataFrame(summary).query("sector==100").round(3).to_string(index=False))
    print(
        scores[scores.width == 7]
        .sort_values("score", ascending=False)
        .head(12)
        .round(4)
        .to_string(index=False)
    )
    print(change[["source", "omit", "event_error_s", "sector_median_s", "gaia_rms_s"]].round(3))
    write_csv(pd.DataFrame(summary), folder / "excess-search.csv")
    write_csv(scores, folder / "excess-peaks.csv")
    write_csv(change, folder / "excess-influence.csv")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=RESULTS)
    analyze(parser.parse_args().out)
