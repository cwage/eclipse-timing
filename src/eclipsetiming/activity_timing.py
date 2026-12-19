"""Remove a local out-of-eclipse baseline and retime HD 268852 without changing windows."""

import argparse
from pathlib import Path

import numpy as np
import pandas as pd

from .activity import TIC, variables
from .cohort_check import trial
from .cohort_forecast import prediction
from .cohort_pixels import forecasts
from .core import DAY, DERIVED, RESULTS, table, write_csv
from .orbit import solve
from .oscillation import harmonics
from .tess import fit_window, windows


def local(o, t, counts, cycles=5):
    """Predict broad variations by interpolation with no data from either eclipse."""
    phase = (t - o.epoch_btjd) / o.inner_days
    outside = abs(phase - 0.5 * np.rint(2 * phase)) > 4 * o.sigma_phase
    y = counts / np.median(counts) - 1
    dt = np.median(np.diff(t)) / o.inner_days
    trig = harmonics(phase, 2)
    for k, ix, delta in windows(o, t):
        start, end = np.searchsorted(phase, [k - 0.5 * cycles, k + 0.5 * cycles])
        area = np.arange(start, end)
        ref = area[outside[area]]
        u = (phase[area] - k) / (cycles / 2)
        h = trig[area]
        # A linear change in both quadratures permits modest waveform drift.
        x = np.column_stack([np.ones_like(u), u, u * u, h, h * u[:, None]])
        sample = x[ref - start]
        if len(ref) < 30 or np.linalg.cond(sample) > 1000:
            yield dict(cycle=k, valid=False)
            continue
        b = solve(sample, y[ref])
        interp = x[ix - start] @ b
        shift, depth, err, _ = fit_window(delta, y[ix] - interp, o.sigma_phase, dt)
        yield dict(
            cycle=k,
            valid=True,
            offset_s=shift * DAY * o.inner_days,
            btjd=o.epoch_btjd + (k + shift) * o.inner_days,
            depth_pct=100 * depth,
            rms_pct=100 * err,
            boundary=abs(shift) > 0.01999,
            semi_pct=100 * np.hypot(b[3], b[4]),
            broad_phase=np.arctan2(b[3], b[4]) / (2 * np.pi),
            background_n=len(ref),
        )


def run(folder):
    o = forecasts("extra").loc[TIC]
    events = table("extra-events", DERIVED)
    events = events[events.tic == TIC]
    logs, rows, holdouts = [], [], []
    for length in (5, 9):
        records: list[dict] = []
        for sec, t, f, _ in variables(o):
            records.extend(dict(tic=TIC, sector=sec, **r) for r in local(o, t, f, length))
        d = pd.DataFrame(records)
        z = d.merge(
            events, on=["tic", "sector", "cycle"], suffixes=("", "_raw"), validate="1:1", how="inner"
        )
        if len(z) != len(events) or len(d) != len(events):
            raise ValueError("Changes to the event list")
        logs.append(z.assign(cycles=length))
        s = z[z.valid].copy()
        for secondary in (False, True):
            use = s.cycle % 1 == 0.5 * secondary
            change = abs(s.loc[use, "offset_s"] - s.loc[use, "offset_s_raw"])
            for label in ("raw", "corrected"):
                chunk = (
                    s
                    if label == "corrected"
                    else s.assign(
                        **{k: s[k + "_raw"] for k in ("offset_s", "depth_pct", "btjd", "boundary")}
                    )
                )
                fit = trial(o, chunk, secondary)[0]
                if fit is None:
                    raise ValueError("No sectors")
                fit.update(
                    cycles=length,
                    method=label,
                    median_abs_change_s=change.median(),
                    p95_abs_change_s=change.quantile(0.95),
                    bounded=chunk.loc[use, "boundary"].sum(),
                )
                rows.append(fit)
                if secondary:
                    continue
                for sec, a in chunk[use & (chunk.sector > 96)].groupby("sector"):
                    expected = prediction(o, a.cycle.to_numpy())
                    holdouts.append(
                        dict(
                            cycles=length,
                            method=label,
                            sector=sec,
                            n=len(a),
                            fixed_s=a.offset_s.median(),
                            wide_s=np.median(a.offset_s - expected),
                        )
                    )
    scores = pd.DataFrame(rows)
    print(
        scores[
            [
                "kind",
                "cycles",
                "method",
                "events",
                "scale",
                "fixed_rms_s",
                "wide_rms_s",
                "median_abs_change_s",
            ]
        ]
        .round(3)
        .to_string(index=False)
    )
    write_csv(scores, folder / "activity-timing.csv")
    write_csv(pd.DataFrame(holdouts), folder / "activity-later.csv")
    write_csv(pd.concat(logs, ignore_index=True), folder / "activity-events.csv")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out", type=Path, default=RESULTS)
    run(p.parse_args().out)
