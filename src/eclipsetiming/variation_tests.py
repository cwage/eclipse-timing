"""Test a second clock in older Gaia G fluxes and remeasure the two eclipses."""

import argparse
from pathlib import Path

import numpy as np
import pandas as pd

from .core import DERIVED, RESULTS, table, targets, write_csv
from .ground import predict_phases
from .orbit import design, rms, solve, summaries
from .oscillation import TIC, basis, gain, harmonics, out_of_eclipse, remove, sincos
from .tess import measure
from .timing import groups, validate


def refit_scales(t, y, h, pred, draws=3000):
    """Block bootstrap with the orbital harmonics re-estimated every time."""
    _, idx = np.unique(np.floor(t / 14), return_inverse=True)
    n = idx.max() + 1
    rng = np.random.default_rng(TIC)
    weights = rng.multinomial(n, np.full(n, 1 / n), size=draws)
    x = np.column_stack([h, pred])
    ans = []
    for w in weights:
        z = np.sqrt(w[idx])
        beta, _, rank, _ = np.linalg.lstsq(x * z[:, None], y * z, rcond=None)
        if rank == x.shape[1]:
            ans.append(beta[-1])
    return n, len(ans), *np.quantile(ans, [0.025, 0.975])


def older_light(o, events, peaks):
    frame = table("archive-photometry", DERIVED)
    d = frame[(frame.tic == TIC) & (frame.source == "Gaia_G")]
    times = d.btjd.to_numpy()
    q = predict_phases(o, times, events)[1]
    y = 100 * (d.flux.to_numpy() / d.flux.median() - 1)
    rows = []
    for m in [3.0, 2.5, 3.5]:
        ok = out_of_eclipse(q, o, m)
        t, flux = times[ok], y[ok]
        h = np.column_stack([np.ones_like(t), harmonics(q[ok], 4)])
        z = remove(h, flux)
        for p in peaks.itertuples():
            pred = sincos(t, p.peak_day) @ np.array([p.sine_pct, p.cos_pct])
            v = remove(h, pred)
            a = v @ z / (v @ v)
            blocks, draws, lo, hi = refit_scales(t, flux, h, pred)
            rows.append(
                dict(
                    tic=TIC,
                    mask_sigma=m,
                    rank=p.rank,
                    frequency_day=p.peak_day,
                    total=len(times),
                    n=len(t),
                    blocks=blocks,
                    draws=draws,
                    scale=a,
                    scale_lo=lo,
                    scale_hi=hi,
                    fixed_gain_pct=gain(z, v),
                    scaled_gain_pct=gain(z, v * a),
                    rms_pct=rms(z),
                )
            )
    return pd.DataFrame(rows)


def compare_timing(o, events, peak):
    d = events[events.tic == TIC]
    rows = []
    with np.load(DERIVED / "curves.npz", allow_pickle=False) as archive:
        for sec, before in d.groupby("sector"):
            t, f = archive[f"t{TIC}_s{sec}"][:, :2].T
            phase = predict_phases(o, t, events)[1]
            w = sincos(t, peak.peak_day)
            local = solve(np.column_stack([basis(t, phase, 25), w]), f)[-2:]
            glob = np.array([peak.sine_pct, peak.cos_pct]) * np.median(f) / 100
            for label, coeff in [("global", glob), ("per_sector", local)]:
                after = pd.DataFrame(
                    [row for row, _, _ in measure(o, t, f - w @ coeff, np.median(np.diff(t)))]
                )
                if not np.array_equal(after.cycle, before.cycle):
                    raise ValueError("Different eclipse sample")
                rows.append(
                    after.assign(
                        tic=TIC,
                        sector=sec,
                        kind=label,
                        original_s=before.offset_s.to_numpy(),
                        change_s=after.offset_s - before.offset_s.to_numpy(),
                    )
                )
    return pd.concat(rows, ignore_index=True)


def compare_scores(o, events, retimed):
    rows = []
    for secondary in (False, True):
        original = summaries(events, TIC, secondary)
        for name, source in [("original", events), *retimed.groupby("kind")]:
            s = summaries(source, TIC, secondary)
            if not s.cycle.equals(original.cycle):
                raise ValueError("Different sectors or cycles")
            cycle = s.cycle.to_numpy()
            y = s.offset.to_numpy()
            g = groups(o, cycle)
            x = design(o, cycle)
            subset = source[(source.tic == TIC) & (source.cycle % 1 == 0.5 * secondary)]
            delta = subset.change_s.to_numpy() if name != "original" else np.zeros(len(subset))
            rows.append(
                dict(
                    tic=TIC,
                    eclipse="shallow" if secondary else "deep",
                    kind=name,
                    n=len(subset),
                    scale=solve(x, y)[-1],
                    bounded=subset.boundary.sum(),
                    fixed_rms_s=rms(validate(x[:, :2], y, g)),
                    gaia_rms_s=rms(validate(x, y, g)),
                    med_abs_change_s=np.median(abs(delta)),
                    max_abs_change_s=max(abs(delta)),
                    max_sector_change_s=max(abs(s.offset - original.offset)),
                )
            )
    return pd.DataFrame(rows)


def run(folder):
    o = targets().loc[TIC]
    events = table("events", DERIVED)
    peaks = table("variation-peaks", RESULTS).query("series=='custom' and rank<=3")
    gaia = older_light(o, events, peaks)
    print(gaia.round(4).to_string(index=False))
    write_csv(gaia, folder / "variation-gaia.csv")
    retimed = compare_timing(o, events, peaks.iloc[0])
    scores = compare_scores(o, events, retimed)
    print(scores.round(4).to_string(index=False))
    write_csv(retimed, folder / "variation-retimed.csv")
    write_csv(scores, folder / "variation-impact.csv")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out", type=Path, default=RESULTS)
    run(p.parse_args().out)
