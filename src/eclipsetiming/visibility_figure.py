"""Compare the short orbit with the change in response to the 24-hour prediction."""

import argparse
from pathlib import Path

import numpy as np
from matplotlib.lines import Line2D

from .core import DERIVED, RESULTS, ROOT, table, targets
from .figures import GRID, INK, MUTED, ORANGE, TEAL, caption, save, start
from .ground import predict_phases
from .oscillation import TIC, lightcurves
from .visibility import offset

SOURCES = [("custom", "Our aperture", INK), ("sap", "SPOC SAP", TEAL), ("pdcsap", "SPOC PDCSAP", ORANGE)]


def folded(o):
    curves = []
    events = table("events", DERIVED)
    for sec, name, t, y in lightcurves(o, events):
        if name != "custom" or sec < 56:
            continue
        phase = predict_phases(o, t, events)[1]
        curves.append(np.column_stack([offset(phase, 0.25) + 0.25, y]))
    x, flux = np.concatenate(curves).T
    n = 200
    index = np.floor((x + 0.25) * n).astype(int)
    summary = [np.quantile(flux[index == i], [0.16, 0.5, 0.84]) for i in range(n)]
    return (np.arange(n) + 0.5) / n - 0.25, np.array(summary).T


def figure():
    fig = start(
        14.25,
        8.7,
        "Where does the 24-hour wave change?",
        "TIC 289095474     /     The strongest change falls near the deep eclipse. The size depends on how we measure it.",
    )
    o = targets().loc[TIC]
    hours = o.inner_days * 24
    qa = table("visibility-shape", RESULTS)
    local = table("visibility-local", RESULTS)
    top = fig.add_axes([0.085, 0.574, 0.536, 0.226])
    bottom = fig.add_axes([0.085, 0.210, 0.536, 0.260])
    right = fig.add_axes([0.750, 0.210, 0.203, 0.590])
    for ax in [top, bottom]:
        for center in [0, hours / 2]:
            ax.axvspan(center - 0.053 * hours, center + 0.053 * hours, color=TEAL, alpha=0.065, lw=0)
            ax.axvline(center, color=TEAL, lw=0.8, alpha=0.4)
        ax.set_xlim(-hours / 4, hours * 0.75)
        ax.grid(axis="y")
        ax.set_xticks(np.arange(-4, 15, 2))
    top.set_title("One orbit in TESS light", fontsize=13)
    x, (lo, y, hi) = folded(o)
    top.fill_between(x * hours, lo, hi, color=INK, alpha=0.13, linewidth=0)
    top.plot(x * hours, y, color=INK, lw=1.75)
    top.tick_params(labelbottom=False)
    top.set_ylabel("Light vs. median  (%)")
    top.set_yticks([-3, -2, -1, 0])
    top.set_ylim(-3.45, 0.77)
    top.text(1.5, -2.55, "Deep eclipse", color=TEAL, weight="bold")
    top.text(hours / 2, -1.92, "Shallow eclipse", color=TEAL, weight="bold", ha="center")
    bottom.set_title("Local weakening of the predicted wave", fontsize=13)
    bottom.set_ylabel("Contrast  (% of wave)")
    bottom.set_xlabel("Hours from the deep eclipse")
    bottom.set_ylim(-15.5, 30.5)
    bottom.axhline(0, color=MUTED, lw=1.0)
    handles = []
    for j, (series, name, color) in enumerate(SOURCES):
        a = qa[(qa.series == series) & qa.with_30min].sort_values("bin")
        x = np.arange(-12, 37)
        ys = a.contrast.to_numpy()[x % 48] * 100
        bottom.plot(x / 48 * hours, ys, marker="o", color=color, lw=1.45, ms=3.2, alpha=0.85)
        handles.append(Line2D([], [], color=color, lw=1.6, ms=4, marker="o", label=name))
        for k, site in enumerate(("deep", "shallow")):
            f = local[(local.series == series) & local.with_30min & (local.site == site)].sort_values(
                "degree"
            )
            pos = 6 - j - k * 4.0
            left, right_value = 100 * f.fraction.to_numpy()
            right.plot([left, right_value], [pos, pos], lw=1.8, color=color)
            for x0, fill in ((left, color), (right_value, "white")):
                right.scatter(x0, pos, s=79, color=fill, edgecolor=color, linewidth=2, zorder=4)
            right.text(-10.8, pos, name, ha="right", va="center", color=color, fontsize=9.8)
    bottom.legend(handles=handles, loc="upper right", frameon=False, fontsize=9.7)
    right.set_title("Local depth fit", fontsize=13)
    right.set_xlim(-10, 30)
    right.set_ylim(-0.75, 7.8)
    right.set_yticks([])
    right.set_xticks([-10, 0, 10, 20, 30])
    right.grid(axis="x")
    right.axvline(0, color=MUTED, lw=1.0)
    right.set_xlabel("Depth change  (% of wave)")
    for pos, word in [(6.85, "Deep eclipse"), (2.73, "Shallow eclipse")]:
        right.text(-10, pos, word, ha="left", weight="bold", color=MUTED)
    right.legend(
        handles=[
            Line2D([], [], label=word, ls="", marker="o", ms=7, mec=INK, mew=1.5, mfc=fill)
            for word, fill in (("Straight background", INK), ("Curved background", "white"))
        ],
        loc="center left",
        bbox_to_anchor=(0.315, 0.49),
        frameon=True,
        edgecolor=GRID,
        fontsize=9.4,
    )
    caption(
        fig,
        "Top left shows median light and the middle 68% of samples in seven fast visits. Below, each point compares a 77-minute window with its two shoulders.\n"
        "The 24-hour wave was predicted from other seasons. All three reductions use the same sky images. The pattern alone cannot identify the varying star.",
    )
    return fig


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=ROOT / "figures")
    save(figure(), parser.parse_args().out / "visibility.png")
