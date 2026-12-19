"""HI-1 field, brightness and timing plots using measurements from real exposures."""

import argparse
from pathlib import Path

import numpy as np
from matplotlib.colors import LinearSegmentedColormap
from scipy.ndimage import median_filter

from .core import DERIVED, RESULTS, ROOT, table, targets
from .figures import INK, MUTED, ORANGE, TEAL, caption, save, start
from .hi_clock import SCIENCE, TIC, dip
from .hi_first import minute


def picture(ax):
    with np.load(DERIVED / "hi-pilot.npz", allow_pickle=False) as z:
        image = z["image"]
        points = z["xy"]
    # Smooth each column separately. The foreground gradient is steep
    # in the detector coordinates and much broader than a star.
    sky = median_filter(image, size=(19, 1), mode="nearest")
    flux = np.arcsinh((image - sky) / 220)
    colors = LinearSegmentedColormap.from_list(
        "sky", ["#08111d", "#142a40", "#2b6175", "#8ed8cf", "#fff4d2", "#ffffff"]
    )
    ax.imshow(flux, origin="lower", interpolation="nearest", cmap=colors, vmin=-0.6, vmax=5.3)
    x, y = points[0]
    ax.set(xlim=(x - 12.7, x + 13.3), ylim=(y - 9.2, y + 10), xticks=[], yticks=[])
    for edge in ax.spines.values():
        edge.set_visible(False)
    for k, tx, ty, label, color in [
        (0, -10.9, -3.7, "Target", "#ffd99b"),
        (1, -10.9, 6.7, "Star A", "#fff"),
        (2, 7.4, 5.2, "Star B", "#fff"),
    ]:
        ax.annotate(
            label,
            xy=points[k],
            xytext=(x + tx, y + ty),
            fontsize=10.7,
            weight="bold",
            color=color,
            arrowprops=dict(arrowstyle="-", color=color, shrinkB=13, lw=1.1),
            va="center",
            ha="left",
        )


def first():
    fig = start(
        13.6,
        8.6,
        "In 2007–10 the eclipses ran half an hour late",
        "STEREO-A watched this field in 2007–10. The eclipses of TIC 350100733 recur every 32 hours and 55 minutes.",
    )
    photo = fig.add_axes([0.065, 0.465, 0.339, 0.356])
    photo.set_title("8 July 2008     /     One HI-1 exposure sequence", fontsize=11.4)
    picture(photo)
    fig.text(
        0.082, 0.432, "Each square is one camera pixel. The two bright stars", color=MUTED, fontsize=9.9
    )
    fig.text(0.082, 0.411, "are 3½ and 5 pixels from the target.", color=MUTED, fontsize=9.9)
    o = targets().loc[TIC]
    bins = table("hi-first-bins", RESULTS)
    visits = table("hi-first", RESULTS)
    bins = bins[bins["sample"] == "first_four"]
    result = visits[(visits.method == "flux") & (visits.visit == "first_four")].iloc[0]
    ax = fig.add_axes([0.494, 0.48, 0.453, 0.341])
    ax.set_title("2,373 measurements    /    Four passes across the field", fontsize=11.6)
    ax.grid(axis="y")
    for star, label, color, marker in [(3, "Star A", "#577d97", "s"), (9, "Star B", "#ad80ad", "^")]:
        s = bins[bins.star == star]
        ax.plot(s.minute, -s.drop_pct, marker, ms=4.5, mew=0, alpha=0.84, label=label, color=color)
    b = bins[bins.star == SCIENCE]
    ax.errorbar(
        b.minute,
        -b.drop_pct,
        yerr=b.err_pct,
        fmt="o",
        ms=5.2,
        mec="white",
        mew=0.5,
        color=INK,
        ecolor="#788994",
        elinewidth=0.9,
        label="Target",
        zorder=4,
    )
    grid = np.linspace(-180, 180, 501)
    ax.plot(grid, -result.depth_pct * dip((grid - result.delay_min) / minute(o), o), lw=2, color=TEAL)
    ax.axvline(0, color=ORANGE, ls=(0, (3, 3)), lw=1.2, zorder=1)
    ax.annotate(
        "TESS clock",
        xy=(0, -4.7),
        xytext=(-8, -4.7),
        ha="right",
        va="center",
        color=ORANGE,
        fontsize=9.4,
    )
    ax.annotate(
        f"+{result.delay_min:g} min",
        xy=(result.delay_min, -3.45),
        xytext=(78, -3.7),
        fontsize=10.2,
        color=TEAL,
        weight="bold",
        va="center",
        arrowprops=dict(arrowstyle="-", color=TEAL),
    )
    ax.legend(
        ncol=1, loc="lower left", frameon=False, fontsize=9.1, handletextpad=0.4, borderaxespad=0.65
    )
    ax.set(
        xlim=(-183, 183),
        ylim=(-5.25, 2.25),
        xticks=np.arange(-180, 181, 60),
        ylabel="Change in light (%)",
        xlabel="Minutes from the original TESS prediction",
    )
    comp = fig.add_axes([0.084, 0.175, 0.499, 0.15])
    comp.set_title("When the dip fell each year", fontsize=11.7)
    comp.grid(axis="x")
    for k, r in enumerate(
        visits[(visits.method == "flux") & (visits.visit != "first_four")].itertuples()
    ):
        comp.plot([r.lo_min, r.hi_min], [k, k], color=INK, lw=1.5)
        comp.scatter(r.delay_min, k, s=35, c=INK, edgecolor="white", lw=0.6, zorder=3)
        comp.scatter(r.wide_min, k, s=55, c=TEAL, marker="|", lw=1.9, zorder=4)
        comp.scatter(
            r.shorter_min, k, s=36, edgecolor=ORANGE, facecolor="none", marker="D", lw=1.1, zorder=4
        )
    comp.set(
        xlim=(-1.5, 46),
        ylim=(3.5, -0.5),
        yticks=np.arange(4),
        yticklabels=["2007", "2008", "2009", "2010"],
        xlabel="Minutes late relative to the original TESS clock",
    )
    comp.set_xticks(np.arange(0, 46, 5))
    for y, label, color in [
        (0.316, "●   Fitted time and formal range", INK),
        (0.284, "│   Wider orbit fitted to TESS", TEAL),
        (0.252, "◇   Period shortened by 0.57 seconds", ORANGE),
    ]:
        fig.text(0.628, y, label, color=color, fontsize=10.7, weight="bold")
    fig.text(
        0.63, 0.198, "Both clocks come close here. The shorter period uses", color=MUTED, fontsize=10.1
    )
    fig.text(
        0.63,
        0.174,
        "these four years to set its value. Other years test it.",
        color=MUTED,
        fontsize=10.1,
    )
    caption(
        fig,
        "Sky subtracted by column in the image. Dots show 15-minute bins of separate brightness measurements with broad changes removed.\n"
        "The curve fits the unbinned observations. Bars show formal errors. July 2008 was used to develop the extraction.  •  NRL / NASA / STEREO / SECCHI",
    )
    return fig


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out", type=Path, default=ROOT / "figures")
    save(first(), p.parse_args().out / "hi-first.png")
