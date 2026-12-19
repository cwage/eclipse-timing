"""One orbit from the posted clip and the independently measured velocity cycle."""

import argparse
from io import BytesIO
from pathlib import Path

import matplotlib
import numpy as np

matplotlib.use("Agg")
import matplotlib.pyplot as plt

from .core import DERIVED, ROOT, table
from .original import HOURS, design, fit, fold

BG = "#0a1420"
TEXT = "#f0f6fa"
MUTED = "#b3c6d7"
GRID = "#243549"
DEEP = "#70ebd6"
SHALLOW = "#ffcc74"
BLUE = "#7cbaff"
RED = "#ffa090"


def make(dest):
    a = table("original-light", DERIVED)
    g = table("original-speeds", DERIVED)
    hours = fold(g.bjd_tdb)
    v = g.v_catalog.to_numpy()
    fitv, _ = fit(g.bjd_tdb, v)
    centers = np.array([0, HOURS / 2, HOURS])
    lo, hi = -2.5, HOURS + 2.5
    use = a.hour.between(lo, hi)
    depth = 100 * a.relative_flux[use].to_numpy()
    if not (
        -5.3 < depth.min() < -4
        and depth.max() < 3.4
        and np.max(abs(v)) < 110
        and np.all(np.diff(a.hour) < 0.057)
    ):
        raise ValueError("Plot would clip measurements")
    plt.rcParams.update(
        {
            "font.family": "DejaVu Sans",
            "text.color": TEXT,
            "axes.facecolor": BG,
            "xtick.color": MUTED,
            "ytick.color": MUTED,
        }
    )
    fig = plt.figure(figsize=(12, 13.2), facecolor=BG)

    def label(x, y, text, size=15, c=TEXT, b=False, align="left"):
        fig.text(
            x, y, text, va="center", ha=align, color=c, fontsize=size, weight="bold" if b else "normal"
        )

    label(0.063, 0.953, "TIC 33445288", 17, DEEP, True)
    label(0.94, 0.953, "TYC 6431-1534-1", 15, MUTED, False, "right")
    label(0.06, 0.889, "Two eclipses every 19 h 10 min", 33, TEXT, True)
    label(0.063, 0.81, "How the light changes", 21, TEXT, True)
    label(0.935, 0.807, "TESS    /    18–19 Sep 2025", 14, MUTED, False, "right")
    label(
        0.063,
        0.771,
        f"{use.sum()} consecutive exposures. Zero is the median light for the observing run.",
        14,
        MUTED,
    )
    first = fig.add_axes((0.146, 0.535, 0.79, 0.191))
    second = fig.add_axes((0.146, 0.146, 0.79, 0.215))
    for ax in (first, second):
        ax.set_xlim(lo, hi)
        for x, color in zip(centers, [DEEP, SHALLOW, DEEP], strict=True):
            ax.axvline(x, color=color, ls=(0, (3.5, 4)), lw=1.4, alpha=0.64, zorder=1)
        ax.set_axisbelow(True)
        ax.grid(axis="y", color=GRID, lw=1.1)
        ax.axhline(0, lw=1.2, color="#486078", zorder=1)
        ax.tick_params(length=0, pad=11, labelsize=14)
        ax.set_xticks(centers, ["0 h", "9 h 35 min", "19 h 10 min"])
        for s in ax.spines.values():
            s.set_visible(False)
    first.set(ylim=(-5.55, 4.8), yticks=[-4, -2, 0, 2], yticklabels=["−4%", "−2%", "0%", "+2%"])
    for x, c, name in zip(centers, [DEEP, SHALLOW, DEEP], ["Deep", "Shallow", "Deep"], strict=True):
        first.text(
            x,
            4.05,
            name,
            ha="center",
            va="center",
            color=c,
            fontsize=16,
            weight="bold",
            bbox=dict(facecolor=BG, edgecolor="none", pad=3),
        )
    first.plot(a.hour[use], depth, color=TEXT, lw=1.0, alpha=0.7)
    first.scatter(a.hour[use], depth, s=9, color=TEXT, lw=0, zorder=5)
    label(0.063, 0.438, "How the star moves", 21, TEXT, True)
    label(0.935, 0.435, "Gaia    /    2014–2019", 14, MUTED, False, "right")
    label(
        0.063,
        0.397,
        "Each dot is a speed measured from a spectrum, placed on the same cycle.",
        14,
        MUTED,
    )
    second.set(
        ylim=(-124, 124), yticks=[-100, -50, 0, 50, 100], yticklabels=["−100", "−50", "0", "+50", "+100"]
    )
    track = np.linspace(0, HOURS, 401)
    guide = design(track) @ fitv
    second.plot(track, guide, color="#dfe9f4", lw=2.1, zorder=2)
    second.scatter(hours, v, c=np.where(v < 0, BLUE, RED), s=74, edgecolors=BG, lw=0.9, zorder=4)
    second.text(
        HOURS * 0.837, 104, "Away from us", ha="center", va="center", color=RED, size=15, weight="bold"
    )
    second.text(
        HOURS * 0.25, -101, "Toward us", ha="center", va="center", color=BLUE, size=15, weight="bold"
    )
    second.text(-0.045, 1.04, "km/s", transform=second.transAxes, ha="center", size=13, color=MUTED)
    label(
        0.063,
        0.074,
        "Gaia’s 44 measurements alone give the same period to the nearest minute.",
        14,
        TEXT,
        True,
    )
    label(
        0.063,
        0.043,
        "The white curve is a fit to Gaia’s velocities with the period set by TESS.",
        13,
        MUTED,
    )
    label(
        0.063,
        0.018,
        "NASA TESS   ·   Sector 97      /      ESA Gaia DR4   ·   DPAC   ·   RVS",
        11.5,
        MUTED,
    )
    buf = BytesIO()
    fig.savefig(buf, format="png", dpi=150)
    plt.close(fig)
    payload = buf.getvalue()
    dest.parent.mkdir(parents=True, exist_ok=True)
    if dest.exists() and dest.read_bytes() == payload:
        print(dest.name, "verified")
        return
    with dest.open("xb") as out:
        out.write(payload)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out", type=Path, default=ROOT / "figures/tic-33445288.png")
    make(p.parse_args().out)
