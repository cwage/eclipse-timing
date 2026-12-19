"""Show the comparison with the 2013/14 HP Aur timing solution."""

import argparse
from pathlib import Path

import numpy as np
from matplotlib.ticker import MultipleLocator

from .cohort_pixels import forecasts
from .core import BJD0, DAY, DERIVED, RESULTS, ROOT, table
from .figures import INK, MUTED, ORANGE, PAPER, TEAL, caption, save, start, years
from .hpaur import LITERATURE, TIC, delay


def draw():
    fig = start(
        13.6,
        8.7,
        "A prediction older than TESS",
        "HP Aurigae    /    TIC 367106469      •      How well did the orbit published by Lacy and colleagues in 2013 predict later eclipses?",
    )
    o = forecasts().loc[TIC]
    s = table("hpaur", LITERATURE).iloc[0]
    series = table("hpaur-light", DERIVED)
    d = table("hpaur-events", RESULTS)
    d = d[d.method == "retained"]
    med = table("hpaur-sectors", RESULTS)
    med = med[med.method == "retained"]
    left = fig.add_axes([0.078, 0.212, 0.30, 0.53])
    right = fig.add_axes([0.475, 0.212, 0.469, 0.53])
    left.set_title("What the usual cut misses", fontsize=13)
    light = series[series.sector == 19]
    t = light.btjd.to_numpy()
    v = 100 * (light.flux.to_numpy() / light.flux.median() - 1)
    n = (t - o.epoch_btjd) / o.inner_days
    q = (n - np.rint(n)) * o.inner_days * 24
    left.axhline(-25, color=MUTED, lw=0.9, linestyle="--")
    for ok, c, lab in [(True, INK, "Originally kept"), (False, ORANGE, "Added back")]:
        take = light.in_original.to_numpy() == ok
        left.scatter(q[take], v[take], s=15, color=c, edgecolor="none", alpha=0.85, label=lab, zorder=3)
    left.legend(
        frameon=False, fontsize=9.2, loc="lower center", ncol=2, columnspacing=1, handletextpad=0.2
    )
    left.set(
        xlim=(-3.5, 3.5),
        ylim=(-55, 8),
        ylabel="Change in TESS light (%)",
        xlabel="Hours from the approximate deep eclipse",
        xticks=range(-3, 4),
    )
    left.grid(axis="y")
    left.text(-3.37, -23.5, "25% cut", color=MUTED, size=9.6)
    right.set_title("A 4.33-year orbit changes the light travel time", fontsize=13)
    grid = np.linspace(1530, 4150, 1400)
    right.axhline(0, color=MUTED, lw=1, linestyle="--")
    right.plot(years(grid), delay(s, grid + BJD0) * DAY, c=TEAL, lw=2.2, label="Published orbit")
    instant = np.array([])
    for kind, marker, col in [("deep", "o", INK), ("shallow", "^", ORANGE)]:
        a = d[d.kind == kind]
        right.scatter(
            years(a.btjd), a.linear_s, s=11, alpha=0.26, color=col, marker=marker, edgecolor="none"
        )
        vals = med[med.kind == kind]
        x = years(a.groupby("sector").btjd.median().loc[vals.sector])
        instant = x
        right.scatter(
            x,
            vals.linear_s,
            s=61,
            marker=marker,
            facecolor=col,
            edgecolor=PAPER,
            lw=1,
            zorder=5,
            label=kind.capitalize(),
        )
    right.legend(
        frameon=False, fontsize=9.6, loc="upper center", ncol=3, handletextpad=0.4, columnspacing=1.2
    )
    right.set(
        xlim=(2019.2, 2026.1),
        ylim=(-265, 305),
        ylabel="Seconds late relative to the published linear clock",
        xlabel="Year",
    )
    right.grid(axis="y")
    right.yaxis.set_major_locator(MultipleLocator(100))
    for i, (x, k) in enumerate(zip(instant, sorted(med.sector.unique()), strict=True)):
        right.text(x, [85, -221, 95, 18][i], f"S{k}", fontsize=9.6, color=MUTED, ha="center")
    caption(
        fig,
        "Left   •   Sector 19 exposures folded on the short orbit. Keeping the bottoms of the dips brings the deep eclipse count there from 3 to 16.\n"
        "Right   •   Large markers are sector medians. Small marks are individual eclipses. No adjustment to the published clock or orbit.\n"
        "With heliocentric dates interpreted as UTC, the deep eclipses arrive 51 seconds early on average. The scatter about that mean is 11 seconds.",
    )
    return fig


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out", type=Path, default=ROOT / "figures")
    save(draw(), p.parse_args().out / "hpaur.png")
