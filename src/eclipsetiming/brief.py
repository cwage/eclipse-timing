"""Two-page print copy with an individual exposure and all nine later visits."""

import argparse
from pathlib import Path

import numpy as np
from matplotlib import pyplot as plt
from matplotlib.lines import Line2D

from . import atlas, early_figure
from .core import DAY, PRIMARY, RESULTS, ROOT, table
from .figures import GRID, INK, MUTED, ORANGE, TEAL
from .frames import stream


def rule(fig, y):
    fig.add_artist(Line2D([0.051, 0.949], [y, y], color=GRID, lw=1, transform=fig.transFigure))


def exposure(fig):
    # Same event as the default viewer, closest retained sample to the fitted centre.
    row, d = next(
        (r, d) for r, d in stream() if r.tic == PRIMARY[1] and r.sector == 73 and r.cycle == 1758
    )
    idx = np.argmin(abs((d["t"] - d["zero"]) * DAY - d["best_s"]))
    im = d["images"][idx]
    ax = fig.add_axes([0.768, 0.741, 0.173, 0.206])
    ax.imshow(np.arcsinh(np.maximum(0, im) / 8), origin="lower", interpolation="nearest", cmap="cividis")
    ax.contour(d["mask"].astype(float), levels=[0.5], colors=["white"], linewidths=0.85)
    ax.set_axis_off()
    fig.text(
        0.854, 0.718, "TIC " + str(row.tic) + "   /   19 Dec 2023", size=9.5, ha="center", color=MUTED
    )
    fig.text(0.854, 0.697, "One TESS exposure, sky removed", size=9.4, ha="center", color=MUTED)


def lead():
    fig = plt.figure(figsize=(12.4, 10.4))
    exposure(fig)
    fig.text(
        0.05,
        0.936,
        "TESS    /    GAIA         •         19 DECEMBER 2026",
        size=11,
        color=TEAL,
        weight="bold",
    )
    fig.text(0.048, 0.869, "The eclipses shift by minutes", size=26, weight="bold")
    fig.text(
        0.05,
        0.807,
        "Two stars take turns passing in front of each other. If the pair also orbits\n"
        "a third body, their light has farther to travel on the far side of the orbit.\n"
        "Even with a steady rhythm, we see their eclipses arrive early or late.",
        fontsize=14,
        linespacing=1.52,
        va="top",
    )
    fig.text(0.05, 0.688, "What the early observations predicted", fontsize=17, weight="bold")
    fig.text(
        0.05,
        0.645,
        "The first three TESS seasons set the period and starting time for each pair. We held both fixed after that.",
        size=12.8,
    )
    fig.text(
        0.05,
        0.613,
        "Two overlapping sets of moving lines in Gaia’s spectra gave an estimate of the changing light travel time.",
        size=12.8,
    )
    data = table("early-checks", RESULTS)
    main = data[
        (data.source == "aperture")
        & (data["shape"] == "trapezoid")
        & (data.weight == "sector")
        & (data.training_seasons == 3)
        & (data["mode"] == "fixed")
    ].set_index("tic")
    xs = [0.05, 0.236, 0.376, 0.54, 0.699, 0.854]
    for xx, s in zip(
        xs, ["TIC", "Short orbit", "Later visits", "Deep dips", "Constant", "Two spectra"], strict=True
    ):
        fig.text(xx, 0.554, s, size=11.6, color=MUTED, weight="bold")
    rule(fig, 0.536)
    for j, tic in enumerate(PRIMARY):
        r = main.loc[tic]
        for i, (xx, s) in enumerate(
            zip(
                xs,
                [
                    str(tic),
                    ("31h 30m", "20h 35m")[j],
                    str(r.visits),
                    str(r.events),
                    f"{r.visits_constant_s:.0f} s",
                    f"{r.visits_outer_s:.0f} s",
                ],
                strict=True,
            )
        ):
            fig.text(
                xx,
                0.492 - 0.049 * j,
                s,
                size=14.4,
                weight="bold" if i in (0, 5) else "normal",
                color=TEAL if i == 5 else INK,
            )
    rule(fig, 0.417)
    fig.text(
        0.05,
        0.387,
        "Root mean square of the median timing errors by visit. The individual errors scatter by roughly a minute.",
        size=11.4,
        color=MUTED,
    )
    fig.text(
        0.05,
        0.327,
        "The change in timing is clearer than the identities of the stars.",
        size=15.2,
        weight="bold",
    )
    fig.text(
        0.05,
        0.294,
        "The two-spectrum clock came closer in all nine visits. It also fit the brightness data better. Three unusually broad\n"
        "spectra drive the direction for TIC 289095474. Drop them from the valid-width sample and the prediction reverses.\n"
        "Both stars have a catalogue history. We chose the targets after examining the archives. Priority remains open.",
        size=12.3,
        linespacing=1.52,
        va="top",
    )
    rule(fig, 0.193)
    future = table("predictions-profiles", RESULTS)
    s = future[(future.tic == PRIMARY[1]) & (future.planned_sector == 124)]
    times = [round(s.one_shift_s.median()), round(s.outer_shift_s.median())]
    fig.text(0.05, 0.15, "What to look for in 2027", size=14.8, weight="bold", color=ORANGE)
    fig.text(
        0.05,
        0.113,
        "The planned November–December 2027 visit to TIC 289095474 separates the predictions by almost 14 minutes.",
        size=12.2,
    )
    fig.text(
        0.05,
        0.078,
        f"One spectrum gives {abs(times[0]) // 60}m {abs(times[0]) % 60:02} s early. Two give {times[1] // 60}m {times[1] % 60:02} s late. Both use the same constant period as the reference.",
        size=12.2,
    )
    fig.text(
        0.05,
        0.029,
        "NASA TESS • MAST TESScut • ESA Gaia and DPAC       /       Browse eclipses.html       /       Methods in docs/early.md",
        size=10.0,
        color=MUTED,
    )
    return fig


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=ROOT / "brief.pdf")
    atlas.build(parser.parse_args().out, [lead, early_figure.page])
