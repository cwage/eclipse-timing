"""Compare the TESS and Gaia clocks to the velocities in Fleming et al. 1989, Table III."""

import argparse
from pathlib import Path

import numpy as np
import pandas as pd
from astropy.timeseries import LombScargle
from scipy.optimize import minimize_scalar
from scipy.signal import find_peaks

from .core import DAY, DERIVED, RESULTS, ROOT, table, targets, write_csv
from .ground import bjd, predict_phases
from .orbit import orbit, rms, solve
from .spectra import Spectra, search

TIC = 350100733
LITERATURE = ROOT / "data/literature"


def load():
    o = targets().loc[TIC]
    sp = Spectra.load(TIC)
    early = table("fleming1989", LITERATURE)
    t = bjd(early.hjd.to_numpy(), o)
    return o, sp, early, t


def period_trials(o, d, t):
    y = d.rv_kms.to_numpy()
    night = np.floor(t)
    periods = []
    for k in [None, *np.unique(night)]:
        ok = np.ones(len(t), dtype=bool) if k is None else night != k
        p, power = search(t[ok], y[ok])
        periods.append(
            dict(
                omit_btjd=k,
                n=ok.sum(),
                period_days=p,
                power=power,
                delta_to_tess_s=(p - o.inner_days) * DAY,
            )
        )
    ls = LombScargle(t - t.mean(), y)
    df = 0.05 / np.ptp(t)
    f = np.arange(0.1, 10, df)
    power = ls.power(f)
    peaks = find_peaks(power)[0]
    rivals = []
    for i in peaks[np.argsort(-power[peaks])[:20]]:
        result = minimize_scalar(
            lambda freq: -ls.power(freq),
            bounds=(f[i] - 2 * df, f[i] + 2 * df),
            method="bounded",
            options={"xatol": 1.0e-11},
        )
        rivals.append(dict(method="free", period_days=1 / result.x, power=-result.fun))
    rivals.append(dict(method="TESS", period_days=o.inner_days, power=ls.power(1 / o.inner_days)))
    return pd.DataFrame(periods), pd.DataFrame(rivals)


def transfer(o, sp, d, t):
    y = d.rv_kms.to_numpy()
    dates = np.r_[sp.t, t]
    train = np.arange(len(dates)) < len(sp.t)
    _, v = orbit(o, dates)
    base = (dates - o.epoch_btjd) / o.inner_days
    linear, wide = predict_phases(o, dates, table("events", DERIVED))
    rows = []
    data = d.assign(btjd=t, ref_phase=base[~train] % 1)
    for name, phase in [("reference", base), ("linear", linear), ("orbit", wide)]:
        q = phase * 2 * np.pi
        x = np.column_stack((np.ones_like(q), -np.sin(q), np.cos(q), v))
        early = solve(x[~train, :3], y)
        old_fit = x[~train, :3] @ early
        data[name + "_old_fit"] = old_fit
        for mode, n in [("sine", 2), ("free_phase", 3), ("plus_drift", 4)]:
            b = solve(x[train, :n], sp.v)
            predicted = x[~train, :n] @ b
            data[name + "_" + mode] = predicted
            rows.append(
                dict(
                    clock=name,
                    model=mode,
                    gaia_rms_kms=rms(sp.v - x[train, :n] @ b),
                    old_prediction_rms_kms=rms(y - predicted),
                    correlation=np.corrcoef(y, predicted)[0, 1],
                    old_free_offset_cycles=np.arctan2(early[2], early[1]) / (2 * np.pi),
                    old_free_semiamp_kms=np.hypot(early[1], early[2]),
                    old_free_rms_kms=rms(y - old_fit),
                    gaia_gamma=b[0],
                    gaia_sine=b[1],
                    gaia_cosine=b[2] if n > 2 else 0.0,
                    gaia_drift=b[3] if n == 4 else 0.0,
                )
            )
    return pd.DataFrame(rows), data


def run(folder):
    o, sp, d, t = load()
    periods, peaks = period_trials(o, d, t)
    result, points = transfer(o, sp, d, t)
    for name, df in [("periods", periods), ("peaks", peaks), ("transfer", result), ("epochs", points)]:
        write_csv(df, folder / f"fleming-{name}.csv")
    print(periods.head(1).to_string(index=False))
    print(result[result.model == "sine"].round(3).to_string(index=False))


def figure():
    from .figures import INK, ORANGE, TEAL, caption, start

    o, sp, _, _ = load()
    d = table("fleming-epochs", RESULTS)
    periods = table("fleming-periods", RESULTS)
    ref = table("fleming-transfer", RESULTS).iloc[0]
    fig = start(
        13.6,
        8.5,
        "The star in Table III",
        "Fleming and colleagues listed 1E 1022.6+1121 as a suspected RS CVn system in 1989. TESS calls it TIC 350100733.",
    )
    grid = np.linspace(0, 1, 401)
    modern = ref.gaia_gamma - ref.gaia_sine * np.sin(2 * np.pi * grid)
    for j in range(2):
        ax = fig.add_axes([0.08 + j * 0.476, 0.555, 0.394, 0.24])
        ax.set_title(
            "1985–87    /    15 published velocities" if not j else "2015–19    /    31 Gaia velocities",
            fontsize=12.1,
        )
        ax.plot(grid, modern, color=TEAL, linewidth=1.8, label="Gaia sine fit", zorder=1)
        if j == 0:
            ax.errorbar(
                d.ref_phase,
                d.rv_kms,
                yerr=d.rv_error_kms,
                fmt="o",
                ms=6,
                elinewidth=0.8,
                color=ORANGE,
                mec="white",
                mew=0.55,
                zorder=3,
            )
            ax.set_ylabel("Radial velocity (km/s)")
            ax.legend(frameon=False, loc="upper left", fontsize=9)
        else:
            phase = ((sp.t - o.epoch_btjd) / o.inner_days) % 1
            ax.scatter(phase, sp.v, s=37, c=INK, edgecolors="white", lw=0.55)
        ax.set(
            ylim=(-56, 119),
            xlim=(-0.025, 1.025),
            xticks=[0, 0.25, 0.5, 0.75, 1],
            xlabel="Phase on the TESS reference clock",
        )
        ax.grid(axis="y")
    ax = fig.add_axes([0.08, 0.185, 0.87, 0.224])
    sec = 72
    with np.load(DERIVED / "curves.npz", allow_pickle=False) as arrays:
        bt, flux = arrays[f"t{TIC}_s{sec}"][:, :2].T
    q = (bt - o.epoch_btjd) / o.inner_days
    start_cycle = int(np.ceil(q.min() + 0.15))
    take = (q >= start_cycle - 0.15) & (q < start_cycle + 3.85)
    ax.scatter(
        (q[take] - start_cycle) * o.inner_days,
        100 * (flux[take] / np.median(flux) - 1),
        s=3,
        color=INK,
        lw=0,
    )
    for k in range(4):
        ax.axvline(k * o.inner_days, c=ORANGE, lw=1, alpha=0.65, zorder=0, ls="--")
    ax.set_title("TESS sector 72    /    Four turns of the pair", fontsize=12.1)
    ax.set(
        xlim=(-0.15 * o.inner_days, 3.85 * o.inner_days),
        ylabel="Flux change (%)",
        xlabel="Days from the first reference eclipse in this interval",
    )
    ax.grid(axis="y")
    caption(
        fig,
        f"Top   •   The earlier velocities alone favour {periods.period_days.iloc[0]:.5f} days. The modern {o.inner_days:.5f}-day clock misses their phase by about a tenth of a turn.\n"
        "Bottom   •   Individual exposures relative to the sector median. Dashed lines mark predicted deep eclipses. Time coverage is unchanged.",
    )
    return fig


def draw(folder):
    from .figures import save

    save(figure(), folder / "fleming.png")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--figure", action="store_true")
    p.add_argument("--out", type=Path)
    args = p.parse_args()
    if args.figure:
        draw(args.out or ROOT / "figures")
    else:
        run(args.out or RESULTS)
