"""Show two actual spectra and the velocity sequence without interpolation between dates."""

import argparse
from pathlib import Path

import numpy as np
from matplotlib.ticker import MultipleLocator

from .core import RESULTS, ROOT, table
from .figures import INK, MUTED, ORANGE, TEAL, caption, save, start
from .hi_mrs_relative import get_spectra


def panel(ax, arr, color):
    w, f, iv, q = arr
    selected = (w >= 5163.5) & (w < 5192.0) & (iv > 0) & (q == 0)
    x = w[selected]
    y = f[selected] / np.percentile(f[selected], 95)
    ax.fill_between(x, y, 1.05, color=color, alpha=0.10)
    ax.plot(x, y, color=color, lw=1.7, marker=".", ms=3)
    ax.set(ylim=(0.405, 1.05), xlim=(5163.5, 5192), yticks=[0.5, 0.75, 1.0])
    ax.xaxis.set_major_locator(MultipleLocator(5))
    ax.ticklabel_format(style="plain", useOffset=False)
    ax.grid(axis="y")


def show():
    rows = table("hi-mrs-exposures", RESULTS).sort_values("lmjm")
    data = get_spectra()
    a, b = rows.iloc[0], rows.iloc[2]
    shift = table("hi-mrs-shifts", RESULTS)
    d = shift[(shift.night_a == a.obsid) & (shift.night_b == b.obsid)].iloc[0]
    fig = start(
        13.4,
        8.15,
        "The same three lines, six nights apart",
        "TIC 350100733     /     As the bright star moves toward us, its absorption lines shift to shorter wavelengths.",
    )
    ax = fig.add_axes([0.087, 0.555, 0.474, 0.202])
    bx = fig.add_axes([0.087, 0.254, 0.474, 0.202])
    for panel_ax, r, color in [(ax, a, ORANGE), (bx, b, TEAL)]:
        panel(panel_ax, data[f"B{int(r.lmjm)}"], color)
        panel_ax.set_title(
            f"{r.utc[8:10]} November 2023   ·   {r.utc[11:16]} UTC", color=color, fontsize=12
        )
        panel_ax.text(
            1,
            1.10,
            f"{r.rv_br1:+.1f} km/s",
            ha="right",
            color=color,
            fontsize=12,
            weight="bold",
            transform=panel_ax.transAxes,
        )
        for w in [5168.7, 5174.1, 5185.0]:
            panel_ax.axvline(w, color=MUTED, lw=0.9, alpha=0.7, ls=(0, (3, 3)))
    ax.tick_params(labelbottom=False)
    bx.set_xlabel("Vacuum wavelength  (Å)     ·     Dashed lines mark approximate rest positions")
    fig.text(0.025, 0.508, "Relative intensity", color=MUTED, rotation=90, va="center")
    fig.text(0.638, 0.80, "Change between the two nights", fontsize=13.3, weight="bold")
    fig.text(0.638, 0.746, "Average over 2 exposures, then 3", fontsize=10.5, color=MUTED)
    for j, (label, x) in enumerate(
        [
            ("Predicted from Gaia and TESS", d.predicted_kms),
            ("LAMOST catalogue", d.br_kms),
            ("Blue lines measured here", d.B_kms),
            ("Red lines measured here", d.R_kms),
        ]
    ):
        y = 0.679 - 0.051 * j
        fig.text(0.638, y, label, fontsize=10.7, color=MUTED)
        fig.text(
            0.947,
            y,
            f"{x:.1f} km/s".replace("-", "−"),
            fontsize=11,
            color=INK,
            ha="right",
            weight="bold",
        )
    fig.text(0.638, 0.432, "A third visit on 24 April 2024", weight="bold", fontsize=12.2)
    cx = fig.add_axes([0.661, 0.232, 0.279, 0.167])
    g = rows[rows.obsid == rows.obsid.iloc[-1]]
    t = (g.btjd - g.btjd.iloc[0]) * 1440
    cx.plot(t, g.helio_mean_kms, "--", color=MUTED, lw=1.7, label="Predicted", zorder=2)
    cx.errorbar(
        t,
        g.rv_br1,
        yerr=g.rv_br1_err,
        fmt="o",
        ms=7,
        lw=1.4,
        capsize=3,
        color=TEAL,
        label="Measured",
        zorder=3,
    )
    cx.set(
        xlim=(-4, 48),
        ylim=(-3, 12),
        xticks=[0, 22, 44],
        yticks=[0, 5, 10],
        xlabel="Minutes since 12:14 UTC",
        ylabel="km/s",
    )
    cx.legend(loc="upper left", fontsize=9, frameon=False, borderaxespad=0.07)
    cx.grid(axis="y")
    caption(
        fig,
        "Left, one 20-minute spectrum per night around the magnesium triplet, each scaled by its local 95th percentile. Each dot is one spectrum sample.\nSpeeds are relative to the Sun. Catalogue errors do not cover all fibre and exposure effects.  •  LAMOST DR12 v2.0   /   Gaia   /   TESS",
    )
    return fig


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out", type=Path, default=ROOT / "figures")
    save(show(), p.parse_args().out / "hi-mrs.png")
