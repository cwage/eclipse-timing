"""Compare two different geometries on the same measured eclipse profiles."""

import argparse
from pathlib import Path

import numpy as np
from matplotlib.patches import Circle

from .core import DAY, RESULTS, ROOT, table, targets
from .figures import INK, MUTED, ORANGE, TEAL, caption, save, start
from .hi_fetch import TIC
from .hi_shape import model


def geometry(ax, fit, color):
    k = fit.k
    ax.set_aspect("equal")
    ax.set(xlim=(-1.15, 1.15), ylim=(-1.1, 1.94))
    ax.axis("off")
    ax.add_patch(Circle((0, 0), 1, fc="#ebc781", ec="#aa783a", lw=1.2))
    ax.add_patch(Circle((0, fit.impact), k, fc=color, ec=INK, lw=1.1))
    ax.plot([-1.12, 1.12], [fit.impact] * 2, color=INK, ls=(0, (3, 4)), lw=1.2)
    ax.plot([0, 0], [0, fit.impact], color=INK, ls=":", lw=0.9)
    ax.scatter([0, 0], [0, fit.impact], s=14, color=INK, zorder=5)
    ax.text(0, -0.46, f"{100 * k:.0f}%", ha="center", color=INK, fontsize=14, weight="bold")
    ax.text(0, -0.73, f"{fit.inclination:.1f}°", ha="center", color=INK, fontsize=10.8)


def illustrate():
    fits = table("hi-shape-models", RESULTS)
    curves = table("hi-shape-bins", RESULTS)
    o = targets().loc[TIC]
    fit = fits[(fits.visit == "S45") & fits.ratio_input.isin([0.28, 0.55])].sort_values("k")
    bins = curves[(curves.visit == "S45") & (curves.baseline == "local")]
    if len(fit) != 2:
        raise ValueError("Missing comparison geometries")
    fig = start(
        13.4,
        8.0,
        "Two ways to make almost the same eclipse",
        "TIC 350100733    /    A larger companion can block just as much light if it crosses closer to the edge.",
    )
    fig.text(0.066, 0.797, "Halfway through the deep dip", weight="bold", fontsize=12.3)
    fig.text(0.435, 0.797, "Deep eclipse", weight="bold", fontsize=12.3)
    fig.text(0.727, 0.797, "Shallow eclipse", weight="bold", fontsize=12.3)
    fig.text(0.066, 0.753, "Two possible views, drawn to scale", color=MUTED, fontsize=10.4)
    fig.text(
        0.435,
        0.753,
        "TESS sector 45     /     Points combine 31 eclipses of both kinds.",
        color=MUTED,
        fontsize=10.4,
    )
    axes = []
    for j in [0, 1]:
        ax = fig.add_axes([0.435 + 0.292 * j, 0.338, 0.233, 0.37])
        part = bins[bins.phase == j * 0.5]
        ax.grid(axis="y")
        ax.scatter(part.sec / 60, part.loss, s=32, facecolor=INK, edgecolor="white", lw=0.6, zorder=5)
        ax.set(
            xlim=(0, 95),
            xticks=[0, 20, 40, 60, 80],
            xlabel="Minutes from centre",
            ylim=((-0.15, 3.65) if not j else (-0.075, 0.57)),
        )
        ax.invert_yaxis()
        if not j:
            ax.set_ylabel("Light lost  (%)")
        axes.append(ax)
    sec = np.linspace(0, 5700, 301)
    for i, (r, color) in enumerate(zip(fit.itertuples(), [TEAL, ORANGE], strict=True)):
        ax = fig.add_axes([0.055 + i * 0.159, 0.31, 0.168, 0.405])
        geometry(ax, r, color)
        pos = 0.070 + i * 0.157
        fig.text(pos, 0.273, f"Radius ratio    {r.k:.2f}", fontsize=10.3, color=color, weight="bold")
        fig.text(pos, 0.228, f"Error    {r.rms_pct:.4f}%", fontsize=10, color=MUTED)
        loss = model(sec, r.dt, o.inner_days * DAY, [r.r1_a, r.k, r.impact, r.intensity], r.u1, r.u2)
        for j, ax in enumerate(axes):
            ax.plot(sec / 60, loss[:, j], color=color, ls="--" if i else "-", lw=2.4 if i else 3.0)
    fig.text(
        0.435, 0.19, "The two curves overlap at this scale.", fontsize=12.1, weight="bold", color=INK
    )
    fig.text(
        0.435,
        0.144,
        "Both fits use the same data, limb darkening and 10-minute cadence.",
        fontsize=10.1,
        color=MUTED,
    )
    caption(
        fig,
        "Left, illustrative disks at mid-eclipse, with inclination and the companion’s radius as a fraction of the brighter star’s. Colours identify the fits.\nRight, medians in 250-second bins at equal distances before and after eclipse centre. Error is the root mean square over both curves.  •  NASA / TESS",
    )
    return fig


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out", type=Path, default=ROOT / "figures")
    save(illustrate(), p.parse_args().out / "hi-shape.png")
