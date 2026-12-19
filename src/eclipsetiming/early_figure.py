"""Display two individual eclipses and all later visits on the clocks fixed after three seasons."""

import argparse
from pathlib import Path

import numpy as np
from astropy.time import Time
from matplotlib import pyplot as plt
from matplotlib.lines import Line2D

from .core import BJD0, DAY, DERIVED, PRIMARY, ROOT
from .figures import GRID, INK, MUTED, ORANGE, PAPER, TEAL, save
from .frames import key, samples, selected

GRAY = "#7B8D98"


def event_panel(fig, left, tic, sector, archive, data, clocks):
    rows = data[(data.tic == tic) & (data.sector == sector)]
    clock = clocks[(clocks.tic == tic) & (clocks.model == "constant")].iloc[0]
    t, flux = archive[key(tic, sector)][:, :2].T
    events = list(samples(t, clock, rows))
    r, ind = events[len(events) // 2]
    targets = rows[rows.cycle == r.cycle].set_index("model")
    minute = (t[ind] - r.predicted_btjd) * 1440
    values = 100 * flux[ind] / np.median(flux)
    stamp = Time(BJD0 + r.predicted_btjd + r.error_s / DAY, format="jd", scale="tdb").strftime(
        "%d %b %Y"
    )
    ax = fig.add_axes([left, 0.606, 0.402, 0.201])
    fig.text(left, 0.861, f"TIC {tic}", size=15.3, weight="bold")
    fig.text(
        left,
        0.832,
        f"Sector {sector}    /    {stamp} TDB    /    Eclipse {len(events) // 2 + 1} of {len(events)}",
        size=10.3,
        color=MUTED,
    )
    ax.set_xlim(-90, 90)
    ax.set_ylim(95.4, 100.55)
    ax.set_xticks(np.arange(-90, 91, 30))
    ax.set_yticks([96, 97, 98, 99, 100], ["96%", "97%", "98%", "99%", "100%"])
    ax.set_xlabel("Minutes from the constant-period prediction", labelpad=6)
    ax.grid(axis="y", linewidth=0.7, color=GRID)
    ax.tick_params(length=0, pad=5)
    ax.axvline(0, color=GRAY, ls=(0, (4, 3)), lw=1.6)
    for model, color, style in [("one", ORANGE, (0, (1, 1.7))), ("outer", TEAL, "-")]:
        x = (targets.loc[model, "forecast_s"] - r.forecast_s) / 60
        ax.axvline(x, color=color, lw=2.2, ls=style)
    ax.scatter(minute, values, s=19, facecolor=INK, edgecolor=PAPER, lw=0.4, zorder=3)
    ax.scatter(r.error_s / 60, 95.58, marker="^", s=65, facecolor=INK, edgecolor=PAPER, lw=0.7, zorder=6)
    for side in ax.spines.values():
        side.set_visible(False)


def visit_panel(fig, data):
    ax = fig.add_axes([0.247, 0.16, 0.487, 0.263])
    latest = (
        data[["tic", "sector"]].drop_duplicates().sort_values(["tic", "sector"], ascending=[False, True])
    )
    if len(latest) != 9:
        raise ValueError("Incomplete fixed-clock comparison")
    ax.set_xlim(-14, 14)
    ax.set_ylim(-0.65, len(latest) + 0.85)
    ax.set_xticks(range(-12, 13, 4), ["−12", "−8", "−4", "0", "+4", "+8", "+12"])
    ax.set_yticks([])
    ax.set_xlabel("Minutes early (−) or late (+)", labelpad=6)
    ax.grid(axis="x", color=GRID, lw=0.8)
    ax.axvline(0, color=GRAY, ls=(0, (4, 3)), lw=1.5)
    ax.tick_params(length=0, pad=5)
    for side in ax.spines.values():
        side.set_visible(False)
    xcol = [0.04, 0.166, 0.775, 0.87, 0.964]
    for x, title, align in zip(
        xcol,
        ["TIC", "SECTOR", "DIPS", "CONSTANT", "2 SPECTRA"],
        ["left", "left", "right", "right", "right"],
        strict=True,
    ):
        fig.text(x, 0.435, title, fontsize=9.3, color=MUTED, weight="bold", ha=align)
    fig.text(0.247, 0.435, "MEASURED AND PREDICTED OFFSETS", weight="bold", color=MUTED, fontsize=9.3)
    for i, r in enumerate(latest.itertuples()):
        d = data[(data.tic == r.tic) & (data.sector == r.sector)]
        e = d.pivot(index="cycle", columns="model", values="error_s")
        y = len(latest) - 1 - i + (0.72 if i < 2 else 0)
        mid = e.constant.median() / 60
        one = (e.constant - e.one).median() / 60
        outer = (e.constant - e.outer).median() / 60
        ax.plot([0, mid], [y, y], color="#BACCD0", lw=1.8, zorder=1)
        ax.scatter(one, y, marker="x", s=62, color=ORANGE, lw=2, zorder=4)
        ax.scatter(outer, y, s=110, facecolors="none", edgecolors=TEAL, lw=1.7, zorder=4)
        ax.scatter(mid, y, s=22, facecolors=INK, zorder=5)
        yf = ax.get_position().y0 + ax.get_position().height * (y + 0.65) / (len(latest) + 1.5)
        for x, txt, pos, c in zip(
            xcol,
            [
                str(r.tic) if i in (0, 2) else "",
                str(r.sector),
                str(len(e)),
                f"{abs(e.constant.median()):.0f} s",
                f"{abs(e.outer.median()):.0f} s",
            ],
            ["left", "left", "right", "right", "right"],
            [INK, MUTED, MUTED, MUTED, TEAL],
            strict=True,
        ):
            fig.text(
                x,
                yf,
                txt,
                fontsize=10.8,
                weight="bold" if c != MUTED else "normal",
                color=c,
                ha=pos,
                va="center",
            )
    divider = ax.get_position().y0 + ax.get_position().height * 7.5 / 10.5
    fig.add_artist(
        Line2D([0.04, 0.964], [divider, divider], transform=fig.transFigure, lw=0.8, color=GRID)
    )


def page():
    fig = plt.figure(figsize=(12.4, 10.4))
    fig.text(0.04, 0.950, "Three seasons set the clock", size=25, weight="bold")
    fig.text(
        0.04,
        0.916,
        "The clocks stay fixed for every later visit. Each dot in these two dips is one TESS exposure as a percentage of the visit median.",
        size=11.9,
        color=MUTED,
    )
    data = selected("events")
    clocks = selected("clocks")
    with np.load(DERIVED / "curves.npz", allow_pickle=False) as archive:
        for x, tic, sector in zip([0.085, 0.563], PRIMARY, [100, 73], strict=True):
            event_panel(fig, x, tic, sector, archive, data, clocks)
    fig.text(0.04, 0.505, "All nine later visits", fontsize=16, weight="bold")
    fig.text(
        0.04,
        0.470,
        "Each row gives medians for one sector. The last two columns show the size of the median timing error.",
        size=11,
        color=MUTED,
    )
    visit_panel(fig, data)
    handles = [
        Line2D([], [], c=GRAY, lw=1.5, ls=(0, (4, 3)), label="Constant period"),
        Line2D(
            [], [], c=ORANGE, lw=1.8, marker="x", mew=1.7, ms=8, ls=(0, (1, 1.7)), label="One spectrum"
        ),
        Line2D([], [], c=TEAL, lw=1.8, marker="o", mfc=PAPER, mew=1.7, ms=9, label="Two spectra"),
        Line2D([], [], c=INK, ls="none", marker="o", ms=5, label="Measured centre (▲ above)"),
    ]
    fig.legend(
        handles=handles,
        loc="center right",
        bbox_to_anchor=(0.972, 0.512),
        ncol=4,
        columnspacing=1.55,
        handlelength=1.6,
        handletextpad=0.6,
        fontsize=10.3,
        frameon=False,
    )
    fig.text(
        0.04,
        0.057,
        "The two-spectrum prediction is closer in all nine visits. The stars and models were chosen after inspecting the archives.",
        size=11.1,
        weight="bold",
    )
    fig.text(
        0.04,
        0.030,
        "In TIC 289095474, omitting three unusually broad spectra from the valid-width sample reverses the predicted shift.",
        size=10.9,
        color=MUTED,
    )
    return fig


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=ROOT / "figures")
    save(page(), parser.parse_args().out / "early.png")
