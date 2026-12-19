"""Actual detector images and brightening curves from two different visits to the same star."""

import argparse
from pathlib import Path

import numpy as np
from matplotlib.colors import AsinhNorm, LinearSegmentedColormap
from matplotlib.lines import Line2D

from .core import RESULTS, ROOT, table
from .figures import INK, MUTED, ORANGE, PAPER, TEAL, caption, save, start
from .hi_flash_data import PEAK
from .hi_flash_position import centroid

BLUE = "#5276ad"
GOLD = "#ec8531"
NAVY = "#101b29"


def pictures(k2):
    grid = np.full((13, 13), np.nan)
    a = grid.copy()
    b = grid.copy()
    if k2:
        d = table("hi-flash-images", RESULTS).query(f"cadence=={PEAK}")
        m = (
            table("hi-flash-positions", RESULTS)
            .query(f"cadence=={PEAK} and mask=='mask' and baseline=='adjacent' and n==60")
            .iloc[0]
        )
        c = (
            table("hi-k2-position", RESULTS)
            .query("phase==0 and subset=='all' and method=='mask' and degree==4")
            .iloc[0]
        )
        origin = c.loss_x + m.motion_x, c.loss_y + m.motion_y
        a[d.row, d.col] = d.observed
        b[d.row, d.col] = d.extra
    else:
        d = table("hi-flash-tess-pixels", RESULTS).query("idx==3082 and sample=='one'")
        a[d.y, d.x] = d.measured
        b[d.y, d.x] = d.excess
        grid[d.y, d.x] = d.eclipse
        mask = np.zeros_like(grid, dtype=bool)
        mask[d.y, d.x] = d.inside
        origin = centroid(grid, mask)
    return a, b, origin


def maps(fig, y, k2):
    light, resid, loc = pictures(k2)
    glow = LinearSegmentedColormap.from_list(
        "bright", ["#162539", "#285780", "#48a5ad", "#9ae5ca", "#fff7d8"]
    )
    ember = LinearSegmentedColormap.from_list(
        "excess", ["#315b84", "#182437", "#803c4f", "#ec6d35", "#ffd592", "#fffade"], N=512
    )
    for i, im in enumerate((light, resid)):
        field = fig.add_axes([0.612 + i * 0.176, y, 0.155, 0.235])
        field.set_title("One exposure" if i == 0 else "Extra light", fontsize=11.4, pad=8)
        field.set_facecolor(NAVY)
        peak = np.nanmax(im)
        norm = AsinhNorm(
            linear_width=peak * (0.03 if i else 0.004), vmin=-peak * (0.021 if i else 0.001), vmax=peak
        )
        field.imshow(im, cmap=ember if i else glow, norm=norm, origin="lower", interpolation="nearest")
        if i:
            field.scatter(*loc, s=228, linewidths=2.6, facecolor="none", edgecolor=INK)
            field.scatter(*loc, s=228, linewidths=1.25, facecolor="none", edgecolor="white")
        field.set(xticks=[], yticks=[], xlim=(-0.5, 12.5), ylim=(-0.5, 12.5))
        if i:
            field.set_xlabel("Ring at the eclipse position", size=9)
        else:
            field.set_xlabel("13 × 13 pixels  ·  " + ("52″" if k2 else "4.5′") + " across", size=9)


def curve(fig, y, k2):
    ax = fig.add_axes([0.075, y, 0.478, 0.235])
    if k2:
        d = table("hi-flash-history", RESULTS).query(
            "method=='adjacent' and series=='sap' and -7<=relative<=11"
        )
        time = (d.btjd - d.loc[d.relative == 0, "btjd"].item()) * 24
        values = d.measured / 1000
        xlim = (-3.7, 5.7)
        ylim = (901.0, 994.0)
        ticks = np.arange(-3, 6)
        name = "Kepler K2    /    5 July 2017"
        label = "Hours from 03:26 UTC   ·   29.4 minutes per point"
        rise = 100 * (d.measured[d.relative == 0].item() / d.baseline[d.relative == 0].item() - 1)
        where = (0.62, 0.78)
    else:
        d = table("hi-flash-tess-flux", RESULTS).query("idx==3082 and degree==1")
        time = d.minute
        values = d.total / 1000
        xlim = (-63, 113)
        ylim = (16.02, 16.70)
        ticks = np.arange(-60, 111, 20)
        name = "TESS    /    21 November 2023"
        label = "Minutes from 19:30 UTC   ·   200 seconds per point"
        rise = d.adjacent_pct[d.relative == 0].item()
        where = (0.61, 0.83)
    ax.set_title(name, fontsize=12.2, pad=8)
    ax.set(xlim=xlim, ylim=ylim, xlabel=label, ylabel="Thousand electrons / s", xticks=ticks)
    ax.grid(axis="y")
    ax.plot(time, d.previous / 1000, color=TEAL, lw=1.5)
    ax.plot(time, d.following / 1000, color=BLUE, lw=1.5, ls=(0, (3, 1.3)))
    ax.plot(time, values, color=INK, lw=0.65, alpha=0.42)
    ax.scatter(time, values, color=INK, s=16 if k2 else 9, edgecolor="none", zorder=2)
    ax.scatter(
        0, values[d.relative == 0].item(), s=73, facecolor=GOLD, edgecolor=PAPER, lw=1.1, zorder=4
    )
    ax.text(
        *where,
        f"+{rise:.1f}% at the orange dot",
        transform=ax.transAxes,
        fontsize=11,
        color=ORANGE,
        weight="bold",
    )
    if not k2:
        row = d.relative == 3
        ax.scatter(
            time[row], values[row], s=53, marker="s", facecolor=PAPER, edgecolor=MUTED, lw=1.2, zorder=4
        )


def figure():
    fig = start(
        13.9,
        9.2,
        "Two brief brightenings, six years apart",
        "TIC 350100733   /   EPIC 248817572      ·      A 33-hour eclipsing pair     ·     Two of the larger brightenings fall between eclipses.",
    )
    for k2, y in ((True, 0.543), (False, 0.166)):
        curve(fig, y, k2)
        maps(fig, y, k2)
    keys = [
        Line2D([], [], ls="", marker="o", color=INK, ms=5),
        Line2D([], [], lw=1.6, color=TEAL),
        Line2D([], [], lw=1.6, color=BLUE, ls="--"),
        Line2D([], [], ls="", marker="o", color=GOLD, ms=7),
        Line2D([], [], ls="", marker="s", mec=MUTED, mfc=PAPER, ms=6),
    ]
    fig.legend(
        keys,
        [
            "Measured light",
            "One orbit earlier",
            "One orbit later",
            "Exposure shown",
            "Flagged by TESS-SPOC",
        ],
        frameon=False,
        ncol=5,
        loc="lower left",
        bbox_to_anchor=(0.059, 0.829),
        fontsize=10.2,
        columnspacing=2.6,
    )
    caption(
        fig,
        "The percentages compare the marked exposure with the average of the two neighbouring orbits at the same phase. Each detector image has its own scale.\nThe right column subtracts a model of the usual image. The ring marks where light disappears during eclipse. These images cannot resolve the individual stars.",
    )
    return fig


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out", type=Path, default=ROOT / "figures")
    save(figure(), p.parse_args().out / "hi-flash.png")
