"""A comparison of the extra signal, cadence aliases, and eclipse images."""

import argparse
from pathlib import Path

import numpy as np
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.patches import Circle

from .core import DERIVED, RESULTS, ROOT, table, targets
from .figures import INK, MUTED, ORANGE, TEAL, caption, save, start
from .oscillation import ORIGIN, TIC
from .variation_transfer import sample


def figure():
    events = table("events", DERIVED)
    o = targets().loc[TIC]
    peak = table("variation-peaks", RESULTS).iloc[0]
    width, height = 14.0, 10.25
    fig = start(
        width,
        height,
        "A second rhythm in the light of TIC 289095474",
        "The two eclipses repeat every 20 h 35 min. After fitting that pattern, a much smaller rise and fall repeats about every 24 h 19 min.",
    )
    curve = fig.add_axes([0.085, 0.607, 0.387, 0.213])
    curve.set_title("One cycle of the remaining signal")
    t, y, s = sample(o, events).T
    hours = peak.hours
    q = ((t - ORIGIN) * peak.peak_day + peak.phase) % 1
    grid = np.linspace(0, 1, 33)
    mid = (grid[1:] + grid[:-1]) / 2

    def bins(sel):
        return np.array(
            [
                np.median(y[(q >= lo) & (q < hi) & sel])
                for lo, hi in zip(grid[:-1], grid[1:], strict=True)
            ]
        )

    visits = np.array([bins(s == k) for k in np.unique(s)])
    lo, hi = np.percentile(visits, [10, 90], axis=0)
    curve.fill_between(
        mid * hours, lo, hi, color=TEAL, alpha=0.17, lw=0, label="Middle 80% of sector medians"
    )
    u = np.linspace(0, 1, 201)
    curve.plot(
        u * hours, peak.amplitude_pct * np.sin(2 * np.pi * u), color=TEAL, lw=1.85, label="One sine wave"
    )
    curve.scatter(
        mid * hours,
        bins(np.ones_like(s, dtype=bool)),
        s=13,
        color=INK,
        zorder=4,
        label="TESS bin medians",
    )
    curve.set(
        xlim=(0, hours),
        ylim=(-0.26, 0.32),
        xticks=np.arange(0, 25, 4),
        yticks=[-0.2, -0.1, 0, 0.1, 0.2],
        xlabel="Hours into the 24.31 h cycle",
        ylabel="Residual light (%)",
    )
    curve.grid(axis="y")
    curve.legend(frameon=False, loc="upper right", fontsize=8.7, borderpad=0, handlelength=1.6)
    power = fig.add_axes([0.56, 0.607, 0.391, 0.213])
    power.set_title("One sampled wave also gives side peaks")
    data = table("variation-window", RESULTS)
    power.plot(data.frequency_day, data.power, color=INK, lw=1.7, label="TESS residuals")
    power.plot(
        data.frequency_day,
        data.same_sampling,
        color=ORANGE,
        lw=1.45,
        ls="--",
        label="Single wave at the same times",
    )
    power.axvline(1, color=MUTED, lw=0.9, ls=":")
    power.text(1.00045, 0.111, "24 h", fontsize=9, color=MUTED, rotation=90, va="center")
    power.set(
        xlim=(0.972, 1.006),
        ylim=(0, 0.216),
        xticks=np.arange(0.975, 1.006, 0.005),
        xlabel="Cycles per day",
        ylabel="Lomb–Scargle power",
    )
    power.grid(axis="y")
    power.legend(frameon=False, loc="upper left", fontsize=8.6, borderpad=0, handlelength=1.9)
    power.annotate(
        "24.31 h",
        xy=(peak.peak_day, peak.power),
        xytext=(0.991, 0.181),
        arrowprops=dict(arrowstyle="-", lw=0.85, color=MUTED),
        color=INK,
        fontsize=10,
    )
    fig.text(0.065, 0.492, "Where did the light change?", fontsize=13.5, weight="bold")
    fig.text(
        0.065,
        0.462,
        "Each column is one TESS sector. The circle marks the aperture. In sector 18 a pixel near the lower left corner narrowly wins.",
        fontsize=10.5,
        color=MUTED,
    )
    palette = LinearSegmentedColormap.from_list("sky", ["#308AA4", "#12283C", "#DB7343", "#FFF3AE"])
    left = 0.142
    step = 0.0747
    h = (step - 0.005) * width / height
    metadata = table("modulation-controlled", DERIVED)
    with np.load(DERIVED / "modulation-controlled.npz", allow_pickle=False) as d:
        for i, row in enumerate(metadata.itertuples()):
            for k, key in enumerate(["deep", "inphase"]):
                ax = fig.add_axes([left + i * step, 0.3 - k * (h + 0.009), step - 0.005, h])
                field = d[f"s{row.sector}_{key}"]
                ax.imshow(
                    field / np.nanmax(field),
                    origin="lower",
                    cmap=palette,
                    vmin=-0.5,
                    vmax=1,
                    interpolation="nearest",
                )
                ax.add_patch(
                    Circle((row.x, row.y), 2.5, edgecolor="#F5FAFD", lw=0.75, fill=False, alpha=0.92)
                )
                ax.set_axis_off()
                if k == 0:
                    ax.text(
                        0.5,
                        1.09,
                        f"S{row.sector}",
                        color=ORANGE if i == 0 else MUTED,
                        ha="center",
                        transform=ax.transAxes,
                        fontsize=10,
                        weight="bold",
                    )
                if i == 0:
                    ax.text(
                        -0.16,
                        0.5,
                        ["Deep\neclipse", "24.31 h\nsignal"][k],
                        ha="right",
                        va="center",
                        transform=ax.transAxes,
                        fontsize=10.5,
                        weight="bold",
                    )
    fig.text(0.065, 0.135, "Timing control", fontsize=11, weight="bold", color=TEAL)
    fig.text(
        0.208,
        0.135,
        "Subtracting the 24.31 h wave shifts each sector’s median deep eclipse by less than a second.",
        fontsize=11,
    )
    caption(
        fig,
        "Top left shows 32 phase bins after removing 25 orbital harmonics per sector. Top right scales the sampled sine wave to the measured peak.\n"
        "Pixels show fitted light lost in eclipse (top) and in-phase variation with pointing and sky controls (bottom). Each panel has its own scale.\n"
        "Yellow marks a strong positive response, dark blue marks zero and lighter blue marks negative values. TESS cannot separate the stars here.",
    )
    return fig


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=ROOT / "figures")
    save(figure(), parser.parse_args().out / "variation.png")
