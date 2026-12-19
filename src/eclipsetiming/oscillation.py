"""Separate the second orbital harmonic from other variability in TIC 289095474."""

import argparse
from pathlib import Path

import numpy as np
import pandas as pd
from astropy.timeseries import LombScargle
from scipy.optimize import minimize_scalar
from scipy.signal import find_peaks

from .core import DERIVED, PRIMARY, RESULTS, ROOT, table, targets, write_csv
from .ground import predict_phases
from .orbit import rms, solve, summaries
from .timing import groups

TIC = PRIMARY[1]
ORIGIN = 3000.0


def harmonics(q, count):
    theta = 2 * np.pi * q
    return np.column_stack([f(theta * k) for k in range(1, count + 1) for f in (np.sin, np.cos)])


def basis(t, q, count):
    u = (t - t.mean()) / 12
    return np.column_stack([np.ones_like(u), u, u * u, harmonics(q, count)])


def sincos(t, f):
    angle = 2 * np.pi * (t - ORIGIN) * f
    return np.column_stack([np.sin(angle), np.cos(angle)])


def out_of_eclipse(q, o, mask=3.0):
    return abs(q - 0.5 * np.rint(2 * q)) >= mask * o.sigma_phase


def remove(x, y):
    return y - x @ solve(x, y)


def sector_summary(t, y, o, events, sec, kind):
    phase = predict_phases(o, t, events)[1]
    rows = []
    base = basis(t, phase, 2)
    for width in [0.0, 2.5, 3.0, 3.5]:
        take = out_of_eclipse(phase, o, width)
        b = solve(base[take], y[take])
        row = dict(
            tic=TIC,
            sector=sec,
            kind=kind,
            mask_sigma=width,
            n=take.sum(),
            span_days=np.ptp(t),
            amplitude_2f_pct=np.hypot(*b[-2:]),
            minimum_phase=np.arctan2(-b[-2], -b[-1]) / (4 * np.pi),
        )
        if width == 3:
            r = remove(basis(t[take], phase[take], 4), y[take])
            rate = np.arange(0.3, 5.0, 0.002)
            ls = LombScargle(t[take], r)
            p = ls.power(rate)
            p[abs(rate - np.rint(rate * o.inner_days) / o.inner_days) < 2 / np.ptp(t)] = 0.0
            peak = rate[np.argmax(p)]
            row.update(
                peak_day=peak,
                peak_power=p.max(),
                peak_pct=np.linalg.norm(ls.model_parameters(peak)[1:]),
                residual_rms_pct=rms(r),
            )
        rows.append(row)
    return rows


def corrected(t, y, o, events, mask=False):
    phase = predict_phases(o, t, events)[1]
    ix = out_of_eclipse(phase, o, 3.0 if mask else 0.0)
    x = basis(t[ix], phase[ix], 4 if mask else 25)
    return t[ix], remove(x, y[ix])


def lightcurves(o, events):
    sectors = summaries(events, TIC).index
    with (
        np.load(DERIVED / "curves.npz", allow_pickle=False) as custom,
        np.load(DERIVED / "pipeline.npz", allow_pickle=False) as spoc,
    ):
        for sec in sectors:
            a, b = custom[f"t{TIC}_s{sec}"][:, :2].T
            t, sap, pdc = spoc[f"t{TIC}_s{sec}_ffi"].T
            for name, time, flux in [("custom", a, b), ("sap", t, sap), ("pdcsap", t, pdc)]:
                rel = flux / np.nanmedian(flux)
                good = np.isfinite(rel) & (abs(rel - 1) < 0.25)
                yield sec, name, time[good], 100 * (rel[good] - 1.0)


def search(t, y, low=0.1, high=12.0, precision=0.077, count=6):
    df = precision / np.ptp(t)
    freq = np.arange(low, high, df)
    ls = LombScargle(t - ORIGIN, y)
    power = ls.power(freq)
    idx = find_peaks(power)[0]
    out = []
    for i in idx[np.argsort(-power[idx])[:count]]:
        fit = minimize_scalar(
            lambda v: -ls.power(v),
            bounds=(freq[i] - 2 * df, freq[i] + 2 * df),
            method="bounded",
            options={"xatol": 1.0e-11},
        )
        if not fit.success:
            raise RuntimeError(fit.message)
        out.append((fit.x, -fit.fun))
    return out


def sinusoid(t, y, f):
    mat = sincos(t, f)
    b = solve(np.column_stack([np.ones_like(t), mat]), y)[1:]
    return b, np.linalg.norm(b), np.arctan2(b[1], b[0]) / (2 * np.pi)


def gain(y, pred):
    return 100 * (1 - np.sum((y - pred) ** 2) / np.sum(y**2))


def peak_table(t, y, name):
    found = search(t, y)
    first = found[0][0]
    rows = []
    for rank, (f, power) in enumerate(found, 1):
        b, amp, phase = sinusoid(t, y, f)
        window = abs(np.exp(2j * np.pi * (f - first) * (t - ORIGIN)).mean()) ** 2
        rows.append(
            dict(
                series=name,
                rank=rank,
                peak_day=f,
                hours=24 / f,
                power=power,
                sine_pct=b[0],
                cos_pct=b[1],
                amplitude_pct=amp,
                phase=phase,
                window_power=window,
            )
        )
    return rows


def validate_seasons(o, events, series):
    s = summaries(events, TIC)
    partition = groups(o, s.cycle.to_numpy())
    t, y, sec = series.T
    g = pd.Series(sec).map(dict(zip(s.index, partition, strict=True))).to_numpy()
    rows = []
    for j in np.unique(g):
        test = g == j
        x = t[~test]
        train = y[~test]
        [(f, power)] = search(x, train, 0.3, 5, count=1)
        b, amp, phase = sinusoid(x, train, f)
        pred = sincos(t[test], f) @ b
        _, local_amp, local_phase = sinusoid(t[test], y[test], f)
        rows.append(
            dict(
                group=j,
                sectors=" ".join(str(k) for k in s.index[partition == j]),
                n=sum(test),
                frequency_day=f,
                train_power=power,
                train_amp_pct=amp,
                test_amp_pct=local_amp,
                phase_error_cycles=(local_phase - phase + 0.5) % 1 - 0.5,
                cv_gain_pct=gain(y[test], pred),
            )
        )
    return rows


def ground(o, events, peaks):
    out = []
    for band, d in table(f"asassn-{TIC}").groupby("band"):
        t = d.btjd.to_numpy()
        phase = predict_phases(o, t, events)[1]
        keep = out_of_eclipse(phase, o)
        q, t = phase[keep], t[keep]
        y = 100 * (10 ** (-0.4 * d.dmag.to_numpy()[keep]) - 1)
        h = np.column_stack([np.ones_like(q), harmonics(q, 4)])
        z = remove(h, y)
        _, idx = np.unique(np.floor(t / 14), return_inverse=True)
        m = idx.max() + 1
        rng = np.random.default_rng(289095474)
        counts = rng.multinomial(m, np.full(m, 1 / m), size=3000)
        for r in peaks[:3]:
            trial = sincos(t, r["peak_day"]) @ np.array([r["sine_pct"], r["cos_pct"]])
            template = remove(h, trial)
            a, b = np.bincount(idx, template * z), np.bincount(idx, template**2)
            scale = a.sum() / b.sum()
            lo, hi = np.quantile((counts @ a) / (counts @ b), [0.025, 0.975])
            out.append(
                dict(
                    band=band,
                    n=len(t),
                    peak_day=r["peak_day"],
                    rank=r["rank"],
                    scale=scale,
                    scale_lo=lo,
                    scale_hi=hi,
                    sse_gain_fixed_pct=gain(z, template),
                    sse_gain_free_pct=gain(z, scale * template),
                )
            )
    return out


def run(folder):
    events = table("events", DERIVED)
    o = targets().loc[TIC]
    summary = []
    series: dict[str, list] = {k: [] for k in ["custom", "masked", "sap", "pdcsap"]}
    for sec, kind, t, y in lightcurves(o, events):
        summary.extend(sector_summary(t, y, o, events, sec, kind))
        for mask in [False, True] if kind == "custom" else [False]:
            times, res = corrected(t, y, o, events, mask)
            series["masked" if mask else kind].append(
                np.column_stack([times, res, np.full(len(times), sec)])
            )
    all_data = {k: np.concatenate(v) for k, v in series.items()}
    peaks = []
    for kind, a in all_data.items():
        peaks.extend(peak_table(a[:, 0], a[:, 1], kind))
    t, y, sec = all_data["custom"].T
    f0 = peaks[0]["peak_day"]
    ref = table("kliapets2025", ROOT / "data/literature")
    catalogue = (
        pd.DataFrame(summary).query("kind=='custom' and mask_sigma==3").merge(ref, on=["tic", "sector"])
    )
    catalogue["orbital_2f_day"] = 2 / o.inner_days
    catalogue["difference_resolution_elements"] = (
        abs(catalogue.freq_day - 2 / o.inner_days) * catalogue.span_days
    )
    cv = pd.DataFrame(validate_seasons(o, events, all_data["custom"]))
    survey = pd.DataFrame(ground(o, events, peaks))
    local = []
    for sector in np.unique(sec):
        ix = sec == sector
        _, amp, angle = sinusoid(t[ix], y[ix], f0)
        local.append(
            dict(
                sector=int(sector),
                amplitude_pct=amp,
                phase=angle,
                phase_difference=(angle - peaks[0]["phase"] + 0.5) % 1 - 0.5,
            )
        )
    frequency = np.arange(0.94, 1.04, 0.000025)
    power = LombScargle(t - ORIGIN, y).power(frequency)
    clock = sincos(t, f0) @ np.array([peaks[0]["sine_pct"], peaks[0]["cos_pct"]])
    comparison = LombScargle(t - ORIGIN, clock).power(frequency)
    scan = pd.DataFrame(
        dict(
            frequency_day=frequency,
            power=power,
            same_sampling=comparison / comparison.max() * power.max(),
        )
    )
    for label, frame in [
        ("visits", pd.DataFrame(summary)),
        ("catalogue", catalogue),
        ("peaks", pd.DataFrame(peaks)),
        ("validation", cv),
        ("asassn", survey),
        ("phase", pd.DataFrame(local)),
        ("window", scan),
    ]:
        write_csv(frame, folder / f"variation-{label}.csv")
    print(pd.DataFrame(peaks).query("rank<=3").round(6).to_string(index=False))
    print(cv.round(5).to_string(index=False))
    print(survey.round(5).to_string(index=False))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=RESULTS)
    run(parser.parse_args().out)
