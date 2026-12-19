"""Illustrate which K2 points set the apparent eclipse time and which describe the trend."""

import argparse
from pathlib import Path

import numpy as np
from astropy.time import Time
from matplotlib.collections import PolyCollection
from matplotlib.colors import LinearSegmentedColormap

from .core import BJD0, RESULTS, ROOT, table, targets
from .figures import INK, MUTED, ORANGE, PAPER, TEAL, caption, save, start
from .hi_fetch import TIC
from .hi_k2 import CADENCE, read
from .hi_wave import sample_flanks

BLUE = "#5874a7"
PALE = "#e7eeec"
ACCENT = "#9c4921"


def examples(ax, o, record, series, shade):
    profiles = table("hi-wave-profiles", RESULTS)
    wave = profiles[(profiles.method == "sap") & (profiles.cycle == record.cycle)]
    t = series["t"]
    norm = 100 * (series["flux"] / np.median(series["flux"]) - 1)
    period = o.inner_days * 24
    d = (t - o.epoch_btjd) / o.inner_days - record.cycle
    local = abs(d) < 0.1
    flank = sample_flanks(d, d + record.cycle)
    if flank is None or sum(flank) != record.flanks or sum(local) != record.exposures:
        raise ValueError("Inconsistent slope window")
    left = wave.phase * period
    ax.axvspan(-0.10 * period, 0.10 * period, facecolor=PALE)
    ax.scatter(d[flank] * period, norm[flank], s=20, lw=0, color=shade, zorder=4)
    ax.scatter(d[local] * period, norm[local], s=20, lw=0, color=INK, zorder=4)
    ax.plot(left, wave.level_pct, color=shade, lw=1.3, ls=(0, (3, 2)))
    minutes = record.error_s / 60
    date = Time(record.btjd + BJD0, format="jd", scale="tdb").strftime("%-d %B")
    ax.set_title(
        date + "    /    " + ("Rising" if record.slope_pct_hour > 0 else "Falling") + " light",
        fontsize=12,
    )
    ax.text(
        0.965,
        0.935,
        f"{abs(minutes):.1f} min " + ("late" if minutes > 0 else "early"),
        color=INK,
        ha="right",
        va="top",
        transform=ax.transAxes,
        weight="bold",
        bbox=dict(facecolor=PAPER, edgecolor="none", pad=2.5),
    )
    ax.set(
        xlim=(-13.5, 13.5),
        xticks=[-12, -8, -4, 0, 4, 8, 12],
        ylim=(-6.5, 6.5),
        yticks=[-6, -3, 0, 3, 6],
        xlabel="Hours from the reference eclipse",
    )
    ax.grid(axis="y")


def figure():
    d = read()
    o = targets().loc[TIC]
    measurements = table("hi-wave-measurements", RESULTS)
    q = measurements.query("method=='sap' and phase==0 and harmonics==3").sort_values("cycle")
    high = q.loc[q.slope_pct_hour.idxmax()]
    low = q.loc[q.slope_pct_hour.idxmin()]
    fig = start(
        13.7,
        9.7,
        "Eclipses tend to look early when the light is rising",
        "Kepler K2   /   TIC 350100733      ·      The steepest rise and fall during the 2017 run are shown first. All 56 measured eclipses are below.",
    )
    a = fig.add_axes([0.072, 0.563, 0.405, 0.24])
    b = fig.add_axes([0.552, 0.563, 0.405, 0.24])
    examples(a, o, high, d, TEAL)
    examples(b, o, low, d, ORANGE)
    a.set_ylabel("Light relative to median (%)")
    fig.text(
        0.074,
        0.466,
        "The coloured points set the broad trend (dashed). Only the dark points in the shaded band set the eclipse time.",
        fontsize=11,
        color=MUTED,
    )
    ax = fig.add_axes([0.072, 0.148, 0.336, 0.232])
    ax.set_title("Direction of the trend and the time error", fontsize=11.5)
    ax.axhline(0, color=MUTED, lw=0.9)
    ax.axvline(0, color=MUTED, lw=0.8, alpha=0.5)
    ax.scatter(q.slope_pct_hour, q.error_s / 60, c=INK, s=24, lw=0)
    for r, c in [(high, TEAL), (low, ORANGE)]:
        ax.scatter(r.slope_pct_hour, r.error_s / 60, edgecolor=c, s=95, fc="none", lw=1.7, zorder=3)
    ax.grid(axis="y")
    ax.set(
        xlim=(-0.8, 0.8),
        xticks=[-0.6, -0.3, 0, 0.3, 0.6],
        ylim=(-6.2, 3.5),
        yticks=[-6, -4, -2, 0, 2],
        xlabel="Estimated slope at eclipse (% per hour)",
        ylabel="Minutes late or early (−)",
    )
    pred = table("hi-wave-held", RESULTS).query(
        "method=='sap' and sample=='all' and ratio==0.5 and gap==2 and scale==7 and folds==6"
    )
    ax = fig.add_axes([0.49, 0.148, 0.467, 0.232])
    ax.set_title("Predictions with one group of eclipses hidden at a time", fontsize=11.5)
    for i, g in pred.groupby("group"):
        t = (g.cycle - q.cycle.iloc[0]) * o.inner_days
        if i % 2 == 0:
            ax.axvspan(t.min() - 0.5 * o.inner_days, t.max() + 0.5 * o.inner_days, facecolor=PALE)
        for key, c, lab in [("smooth", BLUE, "Date only"), ("smooth_slope", TEAL, "Date and slope")]:
            ax.plot(t, (g[key] - g.predicted_s) / 60, color=c, lw=1.9, label=lab if i == 0 else None)
        ax.scatter(
            t, g.error_s / 60, color=INK, s=21, zorder=3, lw=0, label="Measured" if i == 0 else None
        )
    ax.grid(axis="y")
    ax.legend(loc="lower left", frameon=False, ncol=3, fontsize=9, columnspacing=1.05, handlelength=1.5)
    ax.set(
        xlim=(-2, 80),
        ylim=(-7.6, 3.5),
        yticks=[-6, -4, -2, 0, 2],
        xlabel="Days since the first eclipse",
        ylabel="Minutes late or early (−)",
    )
    caption(
        fig,
        "Times are relative to the Gaia velocity prediction. For the smooth model at right, using the slope reduces the RMS error from 107 to 85 seconds.\nA simple interpolation between dates gives a different result, from 103 to 105 seconds. The link with brightness has no unique physical explanation.",
    )
    return fig


def map_figure():
    d = read()
    o = targets().loc[TIC]
    q = (d["t"] - o.epoch_btjd) / o.inner_days
    turn = np.rint(q)
    frac = q - turn
    x = (turn - turn.min()) * o.inner_days
    y = frac * o.inner_days * 24
    measure = 100 * (d["flux"] / np.median(d["flux"]) - 1)
    values = table("hi-wave-measurements", RESULTS).query("method=='sap' and phase==0 and harmonics==3")
    fig = start(
        13.7,
        8.7,
        "One column for each turn of the pair",
        "EPIC 248817572    /    Kepler K2    ·    1 June to 19 August 2017    ·    Each small rectangle is one 29.4-minute exposure.",
    )
    ax = fig.add_axes([0.082, 0.418, 0.795, 0.378])
    ax.set_facecolor("#edf0ec")
    boxes = np.array([[-1, -1], [-1, 1], [1, 1], [1, -1]]) * np.array([o.inner_days, CADENCE * 24]) / 2
    verts = np.column_stack([x, y])[:, None, :] + boxes[None, :, :]
    cm = LinearSegmentedColormap.from_list(
        "flux", ["#172038", "#23466e", "#39798e", "#83c3ae", "#f6de86", "#e3874c", "#912c36"]
    )
    art = PolyCollection(
        verts, edgecolors="none", antialiaseds=False, array=measure, cmap=cm, clim=(-4.5, 4.5)
    )
    ax.add_collection(art)
    limits = (-o.inner_days / 2, x.max() + o.inner_days / 2)
    ax.set(
        ylabel="Hours from expected deep eclipse",
        xlim=limits,
        ylim=(-16.46, 16.46),
        yticks=[-15, -10, -5, 0, 5, 10, 15],
        xticks=[],
    )
    for y0 in (-0.1 * o.inner_days * 24, 0.1 * o.inner_days * 24):
        ax.axhline(y0, color="white", ls=(0, (3, 4)), lw=0.8)
    cbar = fig.add_axes([0.896, 0.418, 0.013, 0.378])
    scale = fig.colorbar(art, cax=cbar)
    scale.set_label("Light relative to visit median (%)")
    scale.outline.set_visible(False)
    idx = np.argmax(d["flux"])
    ax.scatter(x[idx], y[idx], s=96, lw=1.25, facecolor="none", edgecolor="white")
    ax.text(
        x[idx] - 1.4,
        y[idx] + 1.5,
        "5 July",
        va="bottom",
        ha="right",
        color=INK,
        fontsize=9.5,
        weight="bold",
        bbox=dict(facecolor=PAPER, edgecolor="none", pad=2.0),
    )
    ax.set_title(
        "The narrow dip stays near zero. A broad band of light shifts from one side of the eclipse to the other.",
        fontsize=11.5,
    )
    bx = fig.add_axes([0.082, 0.156, 0.795, 0.172])
    pos = (values.cycle - turn.min()) * o.inner_days
    bx.grid(axis="y")
    bx.axhline(0, color=MUTED, lw=0.8)
    bx.scatter(pos, values.error_s / 60, c=INK, s=25, lw=0)
    bx.set(
        xlim=limits,
        ylim=(-6, 3.1),
        yticks=[-4, -2, 0, 2],
        xlabel="Days from the first reference eclipse in the run",
        ylabel="Minutes late\nor early (−)",
    )
    bx.set_title("Measured time relative to the prediction from Gaia velocities", fontsize=11.5)
    caption(
        fig,
        "Read each column from bottom to top. Pale gaps are missing observations. Dark blue is dimmer and red is brighter. The scale clips at ±4.5%.\nThe dashed lines enclose the timing window. The white circle marks the July brightening. The changes in eclipse timing are too small to see in the upper panel.",
    )
    return fig


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out", type=Path, default=ROOT / "figures")
    args = p.parse_args()
    save(figure(), args.out / "hi-wave.png")
    save(map_figure(), args.out / "hi-orbits.png")
