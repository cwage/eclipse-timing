"""Optical forecasts checked with WISE single-exposure infrared measurements."""

import argparse
from pathlib import Path

import numpy as np

from .core import PRIMARY, RESULTS, ROOT, table, targets
from .figures import GRID, INK, MUTED, ORANGE, PAPER, TEAL, caption, save, start, years
from .hi_fetch import TIC
from .hi_wise_test import choices

PURPLE = "#6B4A93"
COLOURS = (TEAL, PURPLE)


def light(ax, data, clock, r, shade, i, j):
    minutes = np.linspace(-151, 151, 501)
    flux = -r.depth_pct * clock.pulse(minutes / (clock.period * 1440))
    ax.axhline(0, color=MUTED, lw=0.85, zorder=1)
    ax.axvline(0, color=GRID, lw=1.1, zorder=1)
    t = data.minutes.to_numpy()
    f = data.baseline_removed_pct.to_numpy()
    lo, hi = -8.5, 6.3
    for pick, marker, val in [(f < lo, "v", lo + 0.35), (f > hi, "^", hi - 0.35)]:
        ax.scatter(t[pick], np.full(pick.sum(), val), s=44, c=ORANGE, marker=marker, zorder=4)
    ok = (f >= lo) & (f <= hi)
    ax.scatter(t[ok], f[ok], s=22, linewidths=0, color=INK, alpha=0.64, zorder=2)
    ax.plot(minutes, flux, lw=2.8, color=shade, zorder=3)
    ax.set(xlim=(-150, 150), ylim=(lo, hi), xticks=[-120, -60, 0, 60, 120], yticks=[-6, -3, 0, 3, 6])
    ax.grid(axis="y", alpha=0.48)
    ax.text(
        0.0,
        1.026,
        f"{r.depth_pct:.1f}% deep",
        transform=ax.transAxes,
        va="bottom",
        color=shade,
        weight="bold",
        fontsize=10,
        bbox=dict(facecolor=PAPER, edgecolor="none", pad=1.5, alpha=0.94),
    )
    ax.text(
        1.0,
        1.026,
        f"{r.near} points near centre",
        ha="right",
        va="bottom",
        color=MUTED,
        transform=ax.transAxes,
        fontsize=9,
        bbox=dict(facecolor=PAPER, edgecolor="none", pad=1.5, alpha=0.94),
    )
    if j == 0:
        ax.set_ylabel("Light change (%)")
    if i == 2:
        ax.set_xlabel("Minutes from the predicted centre")


def gain(ax, d, r, i):
    q = d.pivot_table(index="visit", columns="clock", values="loss", aggfunc="sum")
    dates = years(d.groupby("visit").btjd.mean().to_numpy())
    y = (q.constant - q[r.chosen]).to_numpy()
    c = np.where(y > 0, TEAL, ORANGE)
    ax.axhline(0, color=MUTED, lw=0.9)
    ax.vlines(dates, 0, y, colors=c, lw=2.2)
    ax.scatter(dates, y, s=29, c=c, edgecolors=PAPER, linewidths=0.55, zorder=3)
    ax.grid(axis="y", alpha=0.6)
    ax.set(
        xlim=(2009.6, 2025.0),
        ylim=(-9, 9.5),
        xticks=[2010, 2014, 2018, 2022, 2024],
        yticks=[-8, -4, 0, 4, 8],
    )
    ax.text(
        0.0,
        1.026,
        f"{r.better} of {r.visits} visits favour the varying clock",
        transform=ax.transAxes,
        color=INK,
        va="bottom",
        fontsize=9.8,
        weight="bold",
        bbox=dict(facecolor=PAPER, edgecolor="none", pad=1.5),
    )
    if i == 2:
        ax.set_xlabel("Year of WISE visit")
    ax.set_ylabel("Drop in squared error")


def figure():
    points = table("hi-wise-points", RESULTS)
    scores = table("hi-wise-scores", RESULTS).query(
        "selection=='standard' and alternative=='constant' and band=='pair'"
    )
    held = table("hi-wise-held", RESULTS).query("selection=='standard'")
    test = table("hi-wise-test", RESULTS).query("selection=='standard' and not trend and preferred")
    fig = start(
        14.5,
        11.6,
        "The dips also show up in infrared light",
        "Individual WISE exposures aligned using the optical clocks. Each dot on the right tests one visit against a constant period.",
    )
    grid = fig.add_gridspec(
        3, 3, left=0.065, right=0.977, bottom=0.132, top=0.783, hspace=0.565, wspace=0.23
    )
    for j, (label, colour) in enumerate(
        zip(
            ["W1   /   3.4 microns", "W2   /   4.6 microns", "Which clock did better?"],
            [TEAL, PURPLE, INK],
            strict=True,
        )
    ):
        x = grid[0, j].get_position(fig).x0
        fig.text(x, 0.854, label, weight="bold", color=colour, fontsize=14)
    for i, tic in enumerate([*PRIMARY, TIC]):
        best, m = choices(targets().loc[tic])
        clock = m[best]
        k = scores[scores.tic == tic].iloc[0]
        a = grid[i, 0].get_position(fig)
        fig.text(a.x0, a.y1 + 0.030, f"TIC {tic}", weight="bold", fontsize=12.3)
        fig.text(
            a.x0 + 0.125,
            a.y1 + 0.030,
            f"Every {clock.period * 24:.1f} hours",
            fontsize=10.2,
            color=MUTED,
        )
        for j, band in enumerate(["w1", "w2"]):
            d = points[(points.tic == tic) & (points.band == band)]
            r = test[(test.tic == tic) & (test.band == band)].iloc[0]
            light(fig.add_subplot(grid[i, j]), d, clock, r, COLOURS[j], i, j)
        gain(fig.add_subplot(grid[i, 2]), held[held.tic == tic], k, i)
    caption(
        fig,
        "Left and middle    •    Visit baselines, orbital waves and the other dip are removed. Only the depth of the coloured curve is fitted here. Triangles mark points off scale.\n"
        "Right    •    A point above zero favours varying travel time. The vertical scale shows the decrease in weighted squared error across both bands with one visit left out.\n"
        "Resampling visits can reverse each overall preference. The fourth field, HD 108526, had widespread saturation in W1 and an inconclusive combined result.",
    )
    return fig


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out", type=Path, default=ROOT / "figures")
    save(figure(), p.parse_args().out / "hi-wise.png")
