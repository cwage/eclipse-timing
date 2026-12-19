"""Show the clock drift in the archived Quick-Look Pipeline files."""

import argparse
from pathlib import Path

import numpy as np

from .core import DAY, DERIVED, RESULTS, ROOT, table, targets
from .figures import INK, ORANGE, TEAL, caption, save, start


def draw():
    fig = start(
        14,
        7.1,
        "How much of the shift came from the clock?",
        "TIC 360951739    /    TESS sector 100      •      Fourteen deep eclipses measured twice on the same public QLP fluxes.",
    )
    o = targets().loc[360951739]
    with np.load(DERIVED / "qlp.npz") as archive:
        left = fig.add_axes([0.08, 0.263, 0.355, 0.455])
        right = fig.add_axes([0.544, 0.263, 0.408, 0.455])
        for sector, color in [(93, TEAL), (100, ORANGE)]:
            _, _, space, native, t, *_ = archive[f"t360951739_s{sector}"].T
            d = space - space[0]
            left.scatter(d, (native - t) * DAY, color=color, s=3, edgecolor="none")
            if sector == 100:
                origin = t[0]
    left.text(13, 7, "Sector 93", ha="center", color=TEAL, fontsize=10.5)
    left.text(7, -65, "Sector 100", ha="center", color=ORANGE, fontsize=10.5)
    left.set(
        ylim=(-130, 18),
        xlim=(-0.5, 28),
        ylabel="QLP time minus recomputed time (s)",
        xlabel="Days from the first exposure of each sector",
    )
    left.grid(axis="y")
    left.set_title("The timestamp error changes each day", fontsize=12.5)
    v = table("qlp-events", RESULTS)
    a = v[(v.tic == o.name) & (v.sector == 100) & (v.series == "sap")]
    x = o.epoch_btjd + a.cycle * o.inner_days - origin
    right.vlines(x, a.qlp_s, a.retimed_s, color="#A5B4B8", lw=1.2, zorder=2)
    right.scatter(x, a.qlp_s, color=ORANGE, marker="s", label="QLP as archived", s=33, zorder=3)
    right.scatter(x, a.retimed_s, color=TEAL, label="Same flux, new times", s=52, zorder=4)
    right.scatter(x, a.custom_s, marker="x", color=INK, label="Our aperture", s=36, lw=1.45, zorder=5)
    right.set_title("What changes when we replace the times", fontsize=12.5)
    right.set(
        xlim=(-0.5, 27),
        ylim=(-875, -610),
        xticks=np.arange(0, 26, 5),
        ylabel="Seconds from the original linear prediction",
        xlabel="Days from the first exposure of sector 100",
    )
    right.grid(axis="y")
    right.legend(
        frameon=False, loc="upper right", fontsize=9.1, ncol=3, handletextpad=0.15, columnspacing=1.0
    )
    summary = table("qlp-eclipses", RESULTS)
    r = summary[(summary.tic == o.name) & (summary.sector == 100) & (summary.series == "sap")].iloc[0]
    caption(
        fig,
        f"Sector medians   •   Archived QLP {r.qlp_s:.0f} s     /     Same flux with recalculated timestamps {r.retimed_s:.0f} s     /     Our aperture on the shared exposures {r.custom_s:.0f} s\n"
        "Negative means early. We used JPL positions of TESS and the target direction. MAST flagged a correction to these QLP files as pending on 19 December 2026.",
    )
    return fig


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out", type=Path, default=ROOT / "figures")
    save(draw(), p.parse_args().out / "clock.png")
