"""TESS localization using direct differences at four orbital phases."""

import argparse
from pathlib import Path

import numpy as np
from astropy.coordinates import SkyCoord
from matplotlib.colors import LinearSegmentedColormap

from .core import DERIVED, RESULTS, ROOT, table, targets
from .figures import INK, MUTED, TEAL, caption, save, start
from .hi_tess import TIC, exposures, midpoint, read


def single_event(ax, o, t, seq, mask):
    chosen = list(exposures(o, t, 0.0))
    cycle, keep, dt = chosen[len(chosen) // 2]
    y = seq[keep][:, mask].astype(float).sum(1)
    wing = abs(dt) >= 4800
    baseline = np.polynomial.Polynomial.fit(dt[wing], y[wing], 2)
    depth = 100 * (y / baseline(dt) - 1)
    center, _, span, p = midpoint(dt, y)
    ax.set_title(f"One eclipse     /     Cycle {cycle} on the TESS clock", fontsize=11.6)
    ax.grid(axis="y")
    ax.axvspan(-20, 20, color="#bae0da", alpha=0.56, zorder=0)
    for sign in [-1, 1]:
        ax.axvspan(80 * sign, 140 * sign, color="#f6d6c4", alpha=0.65, zorder=0)
    ax.plot(dt / 60, depth, ".", ms=5.5, color=INK)
    a, b = (center - span / 2) / 60, (center + span / 2) / 60
    ax.annotate("", (a, -50 * p), (b, -50 * p), arrowprops=dict(arrowstyle="<->", lw=1.5, color=TEAL))
    ax.text(
        0,
        -50 * p + 0.15,
        f"{span / 60:.0f} min",
        ha="center",
        va="bottom",
        weight="bold",
        fontsize=10,
        color=TEAL,
    )
    ax.set(
        xlim=(-152, 152),
        ylim=(-3.7, 0.58),
        xlabel="Minutes from the reference time",
        ylabel="Change in light (%)",
        xticks=np.arange(-120, 121, 60),
    )
    ax.text(-110, -0.5, "Before", ha="center", fontsize=9.6, color="#904323")
    ax.text(110, -0.5, "After", ha="center", fontsize=9.6, color="#904323")


def geometry(ax, o, wcs):
    stars = table("hi-stars", DERIVED)
    source = SkyCoord(o.ra, o.dec, unit="deg")
    field = SkyCoord(stars.ra.iloc[:3], stars.dec.iloc[:3], unit="deg")
    dx, dy = source.spherical_offsets_to(field)
    bx, by = source.spherical_offsets_to(
        wcs.pixel_to_world(
            np.array([-0.5, 12.5, 12.5, -0.5, -0.5]), np.array([-0.5, -0.5, 12.5, 12.5, -0.5])
        )
    )
    ax.fill(bx.arcmin, by.arcmin, color="#e1eeeb", ec=TEAL, lw=1)
    ax.set_title("The two neighbours in the STEREO field", fontsize=11.6)
    for j, label in enumerate(["Target", "Star A", "Star B"]):
        x, y = dx.arcmin[j], dy.arcmin[j]
        ax.scatter(
            [x], [y], s=[32, 100, 72][j], color=TEAL if not j else INK, edgecolors="white", lw=0.8
        )
        title = label if j == 0 else f"{label}   {source.separation(field[j]).arcmin:.1f}′"
        ax.annotate(
            title,
            xy=(x, y),
            xytext=(0, 11),
            textcoords="offset points",
            ha="center",
            weight="bold",
            fontsize=9,
        )
    ax.text(-3.0, -1.95, "TESS field\n13 × 13 pixels", fontsize=9.2, color=TEAL, ha="left", va="center")
    ax.plot([-2.8, -1.08], [-1.91, -1.58], lw=0.9, color=TEAL)
    ax.set(xlim=(5.35, -7), ylim=(-3.4, 5.6), xticks=[], yticks=[])
    ax.set_aspect("equal", adjustable="box")
    ax.axis("off")
    ax.plot([4.62, 3.62], [-2.33, -2.33], color=MUTED, lw=1.4)
    ax.text(4.12, -2.03, "1′", ha="center", fontsize=9, color=MUTED)


def figure():
    fig = start(
        13.6,
        9,
        "Which star loses light?",
        "TESS measured TIC 350100733 every 200 seconds in sector 72. The deep and shallow dips come from the same few pixels.",
    )
    o = targets().loc[TIC]
    data = table("hi-tess-maps", RESULTS)
    area = table("hi-tess-where", RESULTS)
    s, t, seq, mask, wcs = next(x for x in read() if x[0] == 72)
    colors = LinearSegmentedColormap.from_list(
        "loss", ["#172b3d", "#206278", "#27a496", "#99d7be", "#fff5d2"]
    )
    for i, (phase, title) in enumerate(
        [(0, "Outside eclipse"), (0, "Deep dip"), (0.5, "Shallow dip"), (0.75, "Between eclipses")]
    ):
        m = data[(data.sector == s) & (data.phase == phase)]
        row = area[(area.sector == s) & (area.phase == phase)].iloc[0]
        image = m.pivot(index="y", columns="x", values="missing" if i else "baseline").to_numpy()
        axis = fig.add_axes([0.064 + 0.226 * i, 0.485, 0.205, 0.322])
        axis.imshow(
            np.arcsinh(image / (75 if i == 0 else 2)),
            origin="lower",
            interpolation="nearest",
            cmap=colors,
            vmin=-0.18,
            vmax=4.72,
        )
        axis.set(xticks=[], yticks=[])
        for side in axis.spines.values():
            side.set_visible(False)
        axis.set_title(title, fontsize=12)
        label = "Baseline   /   13 cycles" if not i else f"Lost light   /   {int(row.n)} cycles"
        axis.text(0, -0.086, label, fontsize=10, color=MUTED, transform=axis.transAxes)
        if i in (1, 2):
            axis.text(
                0.055,
                0.065,
                f"{row.separation_as:.1f}″ from target",
                transform=axis.transAxes,
                color="#fff",
                fontsize=9.5,
                weight="bold",
            )
        if i == 3:
            axis.text(
                0.055,
                0.065,
                "¾ of a turn",
                transform=axis.transAxes,
                color="#fff",
                fontsize=9.5,
                weight="bold",
            )
    single_event(fig.add_axes([0.084, 0.153, 0.491, 0.217]), o, t, seq, mask)
    geometry(fig.add_axes([0.623, 0.124, 0.337, 0.246]), o, wcs)
    caption(
        fig,
        "At each phase, subtract the middle 40 minutes (green) from a baseline interpolated between the orange windows. Take the median image.\n"
        "The three difference images share one brightness scale. The sky diagram uses positions from Gaia.    •    NASA / MIT / TESS     ·     ESA / Gaia / DPAC",
    )
    return fig


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out", type=Path, default=ROOT / "figures")
    save(figure(), p.parse_args().out / "hi-where.png")
