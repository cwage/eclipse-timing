"""Fold sector medians and within-sector slopes on the wide orbit. Compare to archived QLP."""

import argparse
from pathlib import Path

import numpy as np
from matplotlib.lines import Line2D

from .core import DAY, PRIMARY, RESULTS, ROOT, C, table
from .crosscheck import forecast_values
from .figures import GRID, INK, MUTED, ORANGE, PAPER, TEAL, caption, save, start
from .orbit import design, elements, gaia_days, orbit, projected, solve
from .roberts import TIC
from .velocity_clock import stars


def intervals():
    fig = start(
        14.25,
        8.8,
        "The gaps between eclipses change by seconds",
        "As the upper curve climbs, the next eclipse should take longer to arrive. When the curve falls, the gap should shorten.",
    )
    timing = table("velocity-sectors", RESULTS)
    v = table("speed-sectors", RESULTS)
    objects = stars()
    handles = [
        Line2D(
            [],
            [],
            marker="o",
            color=INK,
            markersize=6,
            linestyle="",
            label="TESS measurement per sector",
        ),
        Line2D([], [], color=TEAL, lw=2.3, label="Gaia orbit scaled to the eclipse times"),
        Line2D(
            [],
            [],
            color=ORANGE,
            lw=1.9,
            linestyle=(0, (4, 2)),
            label="Scale from Gaia’s blended velocities",
        ),
    ]
    fig.legend(
        handles=handles,
        loc="center",
        bbox_to_anchor=(0.5, 0.822),
        ncol=3,
        frameon=False,
        columnspacing=3,
        fontsize=10.7,
    )
    for j, tic in enumerate((*PRIMARY, TIC)):
        o = objects.loc[tic]
        a = timing[(timing.tic == tic) & (timing.kind == "deep")]
        b = v[(v.tic == tic) & (v.kind == "deep") & (v.source == "pixels") & (v.method == "med")]
        if not np.array_equal(a.sector, b.sector):
            raise ValueError("Mismatched time and interval visits")
        n = a.cycle.to_numpy()
        t = o.epoch_btjd + n * o.inner_days
        x = design(o, n)
        y = a.offset.to_numpy()
        fit = solve(x, y)
        pha = ((gaia_days(t) - o.t_periastron) / o.period) % 1
        phase = np.linspace(0, 1, 501)
        z, vel = projected(o.t_periastron + phase * o.period, elements(o))
        scale = float(np.median(a.predicted_s / x[:, 2]))
        factor = o.inner_days * DAY / C
        left = 0.082 + 0.307 * j
        up = fig.add_axes([left, 0.491, 0.259, 0.246])
        lo = fig.add_axes([left, 0.194, 0.259, 0.246])
        up.set_title(f"TIC {tic}    ·    {o.period:.0f} days", fontsize=12.4, pad=10)
        for ax in (up, lo):
            ax.grid(axis="y")
            ax.axhline(0, c="#93A6AC", lw=0.8)
            ax.set_xlim(-0.025, 1.025)
            ax.set_xticks([0, 0.25, 0.5, 0.75, 1])
        for ax, model, values in [
            (up, z, y - x[:, :2] @ fit[:2]),
            (lo, vel * factor, b.raw_kms * factor - fit[1]),
        ]:
            ax.plot(phase, model * scale, color=ORANGE, linestyle=(0, (4, 2)), lw=1.9, zorder=2)
            ax.plot(phase, model * fit[2], color=TEAL, lw=2.3, zorder=3)
            ax.scatter(pha, values, facecolor=INK, edgecolor=PAPER, lw=0.9, s=52, zorder=4)
            ax.margins(y=0.14)
        up.tick_params(labelbottom=False)
        lo.set_xlabel("Fraction of the wide orbit")
        if not j:
            up.set_ylabel("Eclipse delay (seconds)")
            lo.set_ylabel("Change per orbit (seconds)")
    caption(
        fig,
        "Each upper point is a median deep eclipse time after removing the fitted constant period. Each lower point uses only gaps within one visit, relative to that period.\n"
        "Both curves use the same Gaia orbit. The two estimates nearly coincide at right. In the middle they have opposite signs. The stellar spectra can contain light from several stars.\n"
        "Artificial eclipses show small false trends in some tests. The horizontal axis starts at closest approach of the bodies to each other. Each panel has its own vertical scale.",
    )
    return fig


def recheck():
    fig = start(
        14.25,
        8.6,
        "One star, the same eclipses and two sets of timestamps",
        "TIC 364112579    /    Four consecutive visits. The line uses Gaia’s orbit and velocities, with the inner clock fitted only to earlier TESS visits.",
    )
    o, a, baseline = forecast_values()
    events = table("crosscheck-events", RESULTS)
    events = events[events.sector >= 100]
    times = table("crosscheck-sectors", RESULTS)
    times = times[(times["sample"] == "all") & (times.sector >= 100)]
    top = 4070.0
    grid = np.linspace(0, 110, 501)
    line = a * orbit(o, grid + top)[0]
    compare = events[events["mode"] == "late_only"].reset_index(drop=True)
    compare_time = events[events["mode"] == "native"].reset_index(drop=True)
    if not np.array_equal(compare[["sector", "cycle"]], compare_time[["sector", "cycle"]]):
        raise ValueError("Different samples on the two clocks")
    for j, mode in enumerate(("native", "late_only")):
        ax = fig.add_axes([0.084, 0.520 - j * 0.353, 0.864, 0.260])
        ax.grid(axis="y")
        ax.axhline(0, c="#97A8AE", lw=0.8)
        ax.set(xlim=(-1, 110.5), ylim=(-367, 190), yticks=[-300, -200, -100, 0, 100])
        ax.set_title(
            [
                "As archived    /    QLP v01",
                "Same brightness readings    /    Recalculated TESS arrival times",
            ][j],
            fontsize=12.6,
            pad=10,
        )
        frame = events[events["mode"] == mode]
        for sec, part in frame.groupby("sector"):
            t = o.epoch_btjd + part.cycle * o.inner_days - top
            ax.axvspan(t.min(), t.max(), facecolor=GRID, alpha=0.39, zorder=0)
            ax.text(
                0.5 * (t.min() + t.max()),
                160,
                f"Sector {sec}",
                ha="center",
                va="center",
                fontsize=10,
                color=MUTED,
            )
        for kind, ph, marker, color in [("shallow", 0.5, "s", ORANGE), ("deep", 0, "o", INK)]:
            obs = frame[frame.cycle % 1 == ph]
            sector = times[(times.source == mode) & (times.kind == kind)]
            start_at, drift = baseline[kind]
            for d, col, sz in [(obs, "offset_s", 15), (sector, "offset", 68)]:
                xx = o.epoch_btjd + d.cycle * o.inner_days - top
                yy = d[col] - start_at - drift * d.cycle
                if yy.min() < -367 or yy.max() > 135:
                    raise ValueError(f"Data outside display {yy.min()} {yy.max()}")
                ax.scatter(
                    xx,
                    yy,
                    marker=marker,
                    c=color,
                    alpha=0.49 if col == "offset_s" else 1,
                    edgecolors=PAPER if col == "offset" else "none",
                    s=sz,
                    lw=1.1,
                    zorder=4 if col == "offset" else 2,
                )
        ax.plot(grid, line, lw=2.2, color=TEAL, zorder=3)
        ax.set_ylabel("Eclipse delay (s)")
        if j == 0:
            ax.tick_params(labelbottom=False)
        else:
            ax.set_xlabel("Days since TESS date 4070   (BTJD)")
    legend = [
        Line2D([], [], marker=m, ls="", color=c, markersize=7, label=label)
        for m, c, label in [("o", INK, "Deep eclipses"), ("s", ORANGE, "Shallow eclipses")]
    ]
    legend.append(Line2D([], [], lw=2.4, color=TEAL, label="Prediction from Gaia"))
    fig.legend(
        handles=legend,
        loc="center right",
        bbox_to_anchor=(0.956, 0.812),
        frameon=False,
        ncol=3,
        fontsize=10.3,
    )
    caption(
        fig,
        "Large symbols show the sector medians. Small ones are individual eclipses. The two curves are identical. The same linear clock was removed from both panels for each eclipse type.\n"
        "The target and its short period were already known. This is a retrospective check of a flagged archive issue. Applying only this correction still misses the Roberts (2026) catalogue cut.",
    )
    return fig


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out", type=Path, default=ROOT / "figures")
    folder = p.parse_args().out
    for name, draw in (("intervals", intervals), ("recheck", recheck)):
        save(draw(), folder / (name + ".png"))


if __name__ == "__main__":
    main()
