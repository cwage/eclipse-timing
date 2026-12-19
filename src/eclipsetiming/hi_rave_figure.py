"""Direct comparison of a RAVE DR6 line, the saved velocities and published measurements."""

import argparse
from pathlib import Path

import numpy as np

from .core import DERIVED, ROOT, C, table
from .figures import GRID, INK, MUTED, ORANGE, PAPER, TEAL, caption, save, start
from .hi_kovalev import locked
from .hi_rave import predicted, read, score
from .hi_rave_plan import config
from .spectra import CA


def data():
    d = read("ca1")
    _, _, offset = config()
    x = C * np.log(d.wave / (10 * CA[0])) + offset
    curves = {}
    for p in predicted():
        if p.label in ("one", "outer"):
            amp = score(d, p)["amp"]
            curves[p.label] = d.flux + (d.y - amp * (p.scale @ p.columns(d))) * d.error
    return d, x, curves


def lines(ax):
    d, v, q = data()
    ax.set_title("The weakest of three calcium lines")
    ax.errorbar(
        v,
        d.flux,
        d.error,
        fmt="o",
        color=INK,
        mec=PAPER,
        lw=0,
        mew=0.75,
        ecolor=MUTED,
        elinewidth=0.8,
        ms=5.5,
        label="RAVE samples",
    )
    ax.plot(v, q["one"], color=MUTED, lw=2, label="One profile")
    ax.plot(v, q["outer"], color=INK, lw=2.6, ls=(0, (4, 2)), label="Two profiles")
    ax.set(
        ylim=(0.68, 1.064),
        xlim=(-170, 282),
        yticks=np.arange(0.8, 1.051, 0.1),
        xlabel="Velocity at this wavelength (km/s)",
        ylabel="Light relative to the continuum",
    )
    ax.legend(loc="lower center", ncol=3, frameon=False, fontsize=9.8, columnspacing=1.4)
    ax.grid(axis="y")


def speeds(ax):
    p = locked().query("section=='calcium' and omitted==-1").set_index("model")
    r = table("hi-kovalev", DERIVED).iloc[0]
    ax.set_title("How fast were the stars moving?")
    ax.set(
        ylim=(0, 4),
        xlim=(-2, 94),
        yticks=[],
        xlabel="Speed away from us (km/s)",
        xticks=np.arange(0, 91, 15),
    )
    ax.grid(axis="x")
    for y, label, lo, hi, err in [
        (2.85, "Gaia prediction for 2012", p.loc["outer", "slow"], p.loc["outer", "fast"], None),
        (1.1, "Kovalev (2026) fit to RAVE", r.hrv + r.rv2, r.hrv + r.rv1, (r.e2, r.e1)),
    ]:
        ax.text(1.0, y + 0.63, label, weight="bold", fontsize=11)
        ax.plot([lo, hi], [y, y], lw=2.1, color=GRID, zorder=1)
        for a, x in enumerate([lo, hi]):
            color = TEAL if a == 0 else ORANGE
            if err:
                ax.errorbar(
                    x,
                    y,
                    xerr=err[a],
                    fmt="o",
                    ecolor=color,
                    capsize=4,
                    ms=10,
                    color=color,
                    mec=PAPER,
                    mew=1.2,
                    lw=1.6,
                    zorder=4,
                )
            else:
                ax.scatter(x, y, fc=PAPER, marker="D", ec=color, lw=2.2, s=65, zorder=5)
            ax.text(
                x, y - 0.29, f"{x:.1f}", color=color, weight="bold", fontsize=12, ha="center", va="top"
            )
        ax.text(
            (lo + hi) / 2,
            y,
            f"{hi - lo:.1f} apart",
            ha="center",
            va="center",
            color=INK,
            fontsize=10.5,
            bbox=dict(fc=PAPER, ec="none", pad=3),
        )


def figure():
    fig = start(
        14.1,
        7.7,
        "Two speeds in an older spectrum",
        "TIC 360951739    /    RAVE, 27 May 2012. Kovalev selected this observation as a double-lined candidate.",
    )
    lines(fig.add_axes([0.076, 0.295, 0.399, 0.465]))
    speeds(fig.add_axes([0.558, 0.295, 0.382, 0.465]))
    fig.text(0.076, 0.158, "Both models give one broad dip.", fontsize=11.5, weight="bold")
    fig.text(0.558, 0.158, "The lower speeds differ by 13.9 km/s.", fontsize=11.5, weight="bold")
    caption(
        fig,
        "Left, measured light and nominal errors. The models use Gaia velocities, widths and relative strengths. The continuum and total depth can vary.\nRight, the catalogue fit uses the spectrum more broadly. Bars are the published formal errors. The symbols assume the same component assignment.\nRAVE DR6   /   20120527_1259m74_069    •    Kovalev (2026), Table 2    •    ESA / Gaia / DPAC    •    PHOENIX",
    )
    return fig


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out", type=Path, default=ROOT / "figures")
    save(figure(), p.parse_args().out / "hi-rave.png")
