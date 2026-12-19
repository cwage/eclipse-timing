"""Use the changing intervals inside each sector to check the predicted line-of-sight speeds."""

import argparse
from pathlib import Path

import numpy as np
import pandas as pd

from .core import DAY, DERIVED, RESULTS, C, table, write_csv
from .orbit import design, orbit, rms, solve
from .roberts import TIC
from .timing import groups, validate
from .velocity_clock import stars


def slopes(t, y):
    """Median pairwise and ordinary slopes in km/s if t is in days and y in seconds."""
    j, i = np.tril_indices(len(t), -1)
    if np.min(np.diff(t)) <= 0:
        raise ValueError("Events must be time-ordered")
    v = (y[j] - y[i]) / (t[j] - t[i])
    u = t - np.mean(t)
    return np.array([np.median(v), ((y - np.mean(y)) @ u) / (u @ u)]) * (C / DAY)


def sectors(o, obs):
    rows = []
    obs = obs[~obs.boundary].sort_values("cycle").copy()
    obs["expected"] = o.epoch_btjd + o.inner_days * obs.cycle
    obs["path"] = orbit(o, obs.expected.to_numpy())[0]
    for sec, frame in obs.groupby("sector"):
        t = frame.expected.to_numpy()
        if len(t) < 8 or np.ptp(t) < 10.0:
            continue
        obs_v = slopes(t, frame.offset_s.to_numpy())
        pred_v = slopes(t, frame.path.to_numpy())
        rows.append(
            dict(
                sector=sec,
                cycle=frame.cycle.median(),
                offset=frame.offset_s.median(),
                n=len(t),
                span_days=np.ptp(t),
                v_med=obs_v[0],
                v_mean=obs_v[1],
                path_med=pred_v[0],
                path_mean=pred_v[1],
            )
        )
    return pd.DataFrame(rows)


def measure(o, obs, scale, kind, source):
    frame = sectors(o, obs)
    row = dict(tic=o.name, source=source, kind=kind, sectors=len(frame), seasons=0, gaia_scale=scale)
    if not len(frame):
        return [row], None
    frame = frame.sort_values("cycle").reset_index(drop=True)
    n = frame.cycle.to_numpy()
    g = groups(o, n)
    row["seasons"] = len(np.unique(g))
    if row["seasons"] < 4:
        return [row], None
    timing = design(o, n)
    line = frame.offset.to_numpy()
    results = []
    details = []
    for method in ["med", "mean"]:
        v = frame[f"v_{method}"].to_numpy()
        pred = frame[f"path_{method}"].to_numpy()
        x = np.column_stack([np.ones(len(v)), pred])
        flat = validate(x[:, :1], v, g)
        fixed = validate(x[:, :1], v - scale * pred, g)
        timing_cv = np.empty(len(v))
        deleted = []
        fit_scale = solve(x, v)[1]
        control = np.empty(len(v))
        for k in np.unique(g):
            train = g != k
            coef = solve(timing[train], line[train])[-1]
            control[~train] = coef
            diff = v - coef * pred
            timing_cv[~train] = diff[~train] - np.mean(diff[train])
            deleted.append(solve(x[train], v[train])[-1])
        results.append(
            dict(
                **row,
                method=method,
                local_scale=fit_scale,
                min_local=min(deleted),
                max_local=max(deleted),
                constant_kms=rms(flat),
                gaia_kms=rms(fixed),
                timing_kms=rms(timing_cv),
                gaia_better=int(sum(abs(fixed) < abs(flat))),
                timing_better=int(sum(abs(timing_cv) < abs(flat))),
            )
        )
        detail = frame[["sector", "cycle", "n", "span_days"]].copy()
        details.append(
            detail.assign(
                tic=o.name,
                source=source,
                kind=kind,
                method=method,
                season=g,
                raw_kms=v,
                velocity_kms=v - np.mean(v - scale * pred),
                expected_kms=scale * pred,
                cv_timing_scale=control,
                constant_error_kms=flat,
                gaia_error_kms=fixed,
                timing_error_kms=timing_cv,
            )
        )
    return results, pd.concat(details, ignore_index=True)


def analyze(folder):
    data = stars()
    speed = table("velocity-coefficients", folder)
    fixed = speed[(speed.estimator == "pipeline") & ~speed.harmonic].set_index("tic")
    times = pd.concat(
        [
            table("events", DERIVED),
            table("cohort-events", DERIVED).query("tic!=289095474"),
            table("extra-events", DERIVED),
        ]
    ).assign(mode="pixels")
    additional = table("crosscheck-events", folder)
    times = pd.concat([times, additional[additional["mode"] != "pixels"]], ignore_index=True)
    if set(additional.tic) != {TIC} or set(times.tic) != set(data.index):
        raise ValueError("Missing clock inputs")
    rows = []
    details = []
    for (tic, mode), events in times.groupby(["tic", "mode"]):
        for half, kind in [(0.0, "deep"), (0.5, "shallow")]:
            r, d = measure(
                data.loc[tic], events[events.cycle % 1 == half], fixed.loc[tic, "scale"], kind, mode
            )
            rows.extend(r)
            if d is not None:
                details.append(d)
    output = pd.DataFrame(rows)
    write_csv(output, folder / "speed.csv")
    write_csv(pd.concat(details, ignore_index=True), folder / "speed-sectors.csv")
    print(output[output.method == "med"].drop(columns=["method"]).round(2).to_string(index=False))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=RESULTS)
    analyze(parser.parse_args().out)
