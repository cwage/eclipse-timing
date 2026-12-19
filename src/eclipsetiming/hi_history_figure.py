"""Follow the same eclipse relative to one unchanged reference period."""

import argparse
from pathlib import Path

import numpy as np
from astropy.time import Time

from .core import BJD0, RESULTS, ROOT, table, targets
from .figures import INK, MUTED, ORANGE, PAPER, TEAL, caption, save, start, years
from .hi_clock import TIC, dip
from .hi_constant import params
from .hi_epochs import RANGES
from .hi_first import minute
from .orbit import design


def span(ax, pts, row, o, i):
    delta = row.delay_min
    tag = f"{abs(delta):g} min " + ("late" if delta > 0 else "early")
    ax.set_title(row.visit.replace("-", "–"), loc="left", weight="bold")
    ax.text(1.0, 1.065, tag, transform=ax.transAxes, ha="right", color=TEAL, weight="bold", fontsize=11)
    ax.axhline(0, color=MUTED, lw=0.7)
    ax.axvline(0, color=ORANGE, lw=1.5, ls=(0, (3, 3)))
    ax.set(
        ylim=(4.65, -2.55),
        xlim=(-156, 156),
        xticks=[-120, -60, 0, 60, 120],
        yticks=[-2, -1, 0, 1, 2, 3, 4],
    )
    ax.grid(axis="y")
    t = np.arange(-150, 151)
    ax.plot(t, row.depth_pct * dip((t - delta) / minute(o), o), color=TEAL, lw=2.3)
    ax.errorbar(
        pts.minute,
        pts.drop_pct,
        pts.err_pct,
        fmt="o",
        ms=5.7,
        mew=0.7,
        mec=PAPER,
        color=INK,
        ecolor=MUTED,
        elinewidth=1,
    )
    if i == 0:
        ax.set_ylabel("Light lost (%)")
    else:
        ax.tick_params(labelleft=False)
    if i == 1:
        ax.set_xlabel("Minutes from the original TESS prediction")


def figure():
    o = targets().loc[TIC]
    intervals = [f"{a}-{b}" for a, b in RANGES]
    g = table("hi-epochs", RESULTS)
    pts = table("hi-epoch-bins", RESULTS)
    main = g[g.visit.isin(intervals) & (g.method == "flux")]
    fig = start(
        13.9,
        9.2,
        "One pair of stars over nineteen years",
        "TIC 350100733    /    Keep the original TESS period fixed. The dip moves from the right of the orange line to the left.",
    )
    for i, k in enumerate([0, 1, 4]):
        label = intervals[k]
        row = main[main.visit == label].iloc[0]
        p = pts[(pts.visit == label) & (pts.method == "flux")]
        span(fig.add_axes([0.075 + 0.302 * i, 0.548, 0.265, 0.246]), p, row, o, i)

    ax = fig.add_axes([0.075, 0.16, 0.87, 0.243])
    fig.text(
        0.075,
        0.43,
        "A fixed period 0.57 seconds shorter explains much of the drift",
        fontsize=13,
        weight="bold",
    )
    ax.grid(axis="y")
    ax.axhline(0, color=MUTED, lw=0.9)
    x = np.linspace(2007, 2027, 850)
    t = Time(x, format="decimalyear", scale="tdb").jd - BJD0
    coef = params(o)
    for name, colour, style, lab in [
        ("shorter", "#7A5896", "--", "Shorter constant period"),
        ("wide", TEAL, "-", "TESS fit with Gaia’s orbit shape"),
    ]:
        expected = design(o, (t - o.epoch_btjd) / o.inner_days) @ coef[name] / 60.0
        ax.plot(x, expected, color=colour, ls=style, lw=2.0, label=lab)
    for method, marker, fc, lab in [
        ("flux", "o", INK, "Profile fit"),
        ("aperture", "s", PAPER, "Small aperture"),
    ]:
        data = g[g.visit.isin(intervals) & (g.method == method)]
        times = years(data.btjd.to_numpy())
        error = [data.delay_min - data.lo_min, data.hi_min - data.delay_min]
        ax.errorbar(
            times,
            data.delay_min,
            yerr=error,
            fmt=marker,
            color=INK,
            ms=7.5 if marker == "o" else 5,
            mfc=fc,
            mec=INK,
            elinewidth=1.2,
            capsize=3.5,
            label=lab,
            zorder=5,
        )
    ax.set(
        xlim=(2006.65, 2027.35),
        ylim=(-25, 45),
        yticks=[-20, -10, 0, 10, 20, 30, 40],
        xticks=np.arange(2007, 2028, 2),
        ylabel="Minutes late",
    )
    ax.legend(
        ncol=2,
        fontsize=9.7,
        loc="upper right",
        handlelength=2.6,
        columnspacing=1.5,
        borderaxespad=0.25,
        frameon=True,
        facecolor=PAPER,
        edgecolor=PAPER,
        framealpha=0.97,
    )
    caption(
        fig,
        "Top, STEREO HI-1 brightness in 16-minute bins with fitted eclipse shapes. Bottom, five groups of visits placed at their mean dates. Bars show formal errors.\nThe 2008 development visit is omitted from the points. The shorter period was fitted to the first four STEREO-A visits, including that one.    •    NASA / STEREO",
    )
    return fig


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out", type=Path, default=ROOT / "figures")
    save(figure(), p.parse_args().out / "hi-history.png")
