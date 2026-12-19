"""Check phase transfer under small changes of the TESS sampling and reduction."""

import argparse
from pathlib import Path

import numpy as np
import pandas as pd
from astropy.timeseries import LombScargle

from .core import DERIVED, RESULTS, table, targets, write_csv
from .ground import predict_phases
from .oscillation import (
    ORIGIN,
    TIC,
    corrected,
    gain,
    harmonics,
    lightcurves,
    out_of_eclipse,
    remove,
    sincos,
    sinusoid,
)


def sample(o, events):
    return np.concatenate(
        [
            np.column_stack([t0, y0, np.full(len(t0), sec)])
            for sec, kind, t, y in lightcurves(o, events)
            if kind == "custom"
            for t0, y0 in [corrected(t, y, o, events)]
        ]
    )


def alternatives(t, y, sector):
    first = table("variation-peaks", RESULTS)
    for r in first.itertuples():
        if r.rank == 1 or (r.series == "custom" and r.rank <= 3):
            yield (
                r.series + (f"_{r.rank}" if r.rank > 1 else ""),
                r.peak_day,
                np.array([r.sine_pct, r.cos_pct]),
            )
    for d in table("variation-validation", RESULTS).itertuples():
        use = ~np.isin(sector, [int(s) for s in d.sectors.split()])
        b, amp, _ = sinusoid(t[use], y[use], d.frequency_day)
        if abs(d.train_amp_pct - amp) > 1.0e-8:
            raise ValueError("Cannot reconstruct held-out visit model")
        yield f"omit_{d.group}", d.frequency_day, b
    for label, f in [("solar_day", 1.0), ("sidereal_day", 1.00273790935)]:
        yield label, f, sinusoid(t, y, f)[0]


def surveys(o, events):
    gaia = table("archive-photometry", DERIVED)
    gaia = gaia[(gaia.tic == TIC) & (gaia.source == "Gaia_G")]
    others = [("Gaia_G", gaia)]
    others.extend(("ASAS-SN_" + k, d) for k, d in table(f"asassn-{TIC}").groupby("band"))
    for label, data in others:
        times = data.btjd.to_numpy()
        phase = predict_phases(o, times, events)[1]
        keep = out_of_eclipse(phase, o)
        t, q = times[keep], phase[keep]
        y = 100 * (10 ** (-0.4 * data.dmag.to_numpy()[keep]) - 1)
        if label == "Gaia_G":
            y = 100 * (data.flux.to_numpy()[keep] / data.flux.median() - 1)
        h = np.column_stack([np.ones_like(t), harmonics(q, 4)])
        yield label, t, remove(h, y), h


def run(folder):
    events = table("events", DERIVED)
    o = targets().loc[TIC]
    t, y, sector = sample(o, events).T
    freq = table("variation-peaks", RESULTS).iloc[0].peak_day
    best = sinusoid(t, y, freq)[0]
    p = LombScargle(t - ORIGIN, y)
    window = LombScargle(t - ORIGIN, sincos(t, freq) @ best)
    models = list(alternatives(t, y, sector))
    power = []
    for name, f, b in models:
        power.append(
            dict(
                method=name,
                frequency_day=f,
                period_h=24 / f,
                phase=np.arctan2(b[1], b[0]) / (2 * np.pi),
                amp_pct=np.linalg.norm(b),
                custom_power=p.power(f),
                pure_at_cadence=window.power(f),
            )
        )
    report = []
    for series, times, z, h in surveys(o, events):
        for name, f, b in models:
            v = remove(h, sincos(times, f) @ b)
            a = v @ z / (v @ v)
            # Leave out every 14-day block in turn, then re-fit the binary terms.
            block = np.floor(times / 14)
            r = []
            for k in np.unique(block):
                keep = block != k
                x = remove(h[keep], v[keep])
                w = remove(h[keep], z[keep])
                r.append(x @ w / (x @ x))
            report.append(
                dict(
                    method=name,
                    series=series,
                    n=len(times),
                    frequency_day=f,
                    fixed_gain_pct=gain(z, v),
                    scale=a,
                    omit_block_low=min(r),
                    omit_block_high=max(r),
                )
            )
    frame = pd.DataFrame(report)
    print(
        frame.pivot_table(index="method", columns="series", values="fixed_gain_pct").round(2).to_string()
    )
    write_csv(frame, folder / "variation-transfer.csv")
    write_csv(pd.DataFrame(power), folder / "variation-clocks.csv")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out", type=Path, default=RESULTS)
    run(p.parse_args().out)
