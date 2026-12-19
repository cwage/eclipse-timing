"""Show the three high-leverage spectra and the consequence for a future observation."""

import argparse
from pathlib import Path

import numpy as np
import pandas as pd

from .core import DERIVED, PRIMARY, RESULTS, ROOT, table, targets
from .figures import INK, MUTED, ORANGE, PAPER, TEAL, caption, save, start
from .spectra import clock


def figure():
    fig = start(
        14.4,
        8.6,
        "Three visits change the answer",
        "TIC 289095474    /    Gaia accepts the widths marked in orange but flags them as unusually large. These visits span four years.",
    )
    tic = PRIMARY[1]
    ranks = table("broad-ranks", RESULTS)
    mass = table("broad-geometry", RESULTS)
    example = mass[(mass.pair_suns == 2) & (mass.ratio == 0.5)].iloc[0]
    q, v, _ = clock(targets().loc[tic], ranks.btjd.to_numpy(), table("events", DERIVED))
    x = abs(-np.sin(q) * example.K + v * example.D)
    left = fig.add_axes([0.079, 0.27, 0.375, 0.488])
    right = fig.add_axes([0.590, 0.27, 0.348, 0.488])
    left.set_title("The broadest lines land near the largest gaps", fontsize=12.3)
    left.set_xlabel("Predicted speed difference  (km/s)")
    left.set_ylabel("Gaia broadening  (km/s)")
    left.set_ylim(35, 230)
    left.set_xlim(-3, 137)
    left.grid(axis="y")
    for flag, col in [(False, INK), (True, ORANGE)]:
        s = ranks.width_outlier == flag
        left.errorbar(
            x[s],
            ranks.vbroad[s],
            yerr=ranks.vbroad_error[s],
            ls="",
            marker="o",
            color=col,
            mec=PAPER,
            mew=0.7,
            ms=8 if flag else 6,
            elinewidth=1.15,
            capsize=2,
        )
    for xi, (_, r), tx, ty in zip(
        x[ranks.width_outlier],
        ranks[ranks.width_outlier].iterrows(),
        (103, 78, 102),
        (128, 176, 205),
        strict=True,
    ):
        label = pd.Timestamp(r.date_tdb).strftime("%d %b %Y")
        left.annotate(
            label,
            (xi, r.vbroad),
            xytext=(tx, ty),
            va="center",
            ha="right",
            arrowprops=dict(arrowstyle="-", color=ORANGE, lw=1.0, shrinkB=5),
            weight="bold",
            color=ORANGE,
        )
    right.set_title("Forecast for the late 2027 TESS visit", fontsize=12.3)
    clocks = pd.concat([table(k, RESULTS) for k in ("gaia-profiles", "trimmed-profiles", "broad-fits")])
    clocks = clocks[(clocks.tic == tic) & (clocks.model == "outer") & (clocks.excluded == -1)].set_index(
        "mask"
    )
    future = table("predictions-profiles", RESULTS)
    pred = future[(future.tic == tic) & (future.planned_sector == 124)]
    per_scale = pred.outer_shift_s.median() / pred.outer_scale.iloc[0] / 60
    right.axvline(0, color=MUTED, lw=1.1)
    right.axvline(pred.shift_s.median() / 60, color=TEAL, lw=1.6, ls=(0, (3, 2)))
    for i, (label, name) in enumerate(
        [
            ("All with valid velocities", "all"),
            ("Valid broadening only", "valid"),
            ("Drop the two broadest", "trim"),
            ("Drop all three flagged", "unflagged"),
        ]
    ):
        p = clocks.loc[name]
        z = per_scale * p.A
        y = 3 - i
        color = INK if i < 2 else ORANGE
        right.plot(
            [p.low * per_scale, p.high * per_scale], [y, y], color=color, lw=3.0, solid_capstyle="round"
        )
        right.scatter(z, y, color=color, s=95, edgecolors=PAPER, linewidth=1.0, zorder=4)
        right.text(
            -8.55,
            y + 0.27,
            f"{int(p.n)}    {label}",
            va="bottom",
            fontsize=10.0,
            weight="bold",
            bbox=dict(facecolor=PAPER, edgecolor="none", pad=1),
        )
        right.text(
            12.8,
            y + 0.27,
            f"{z:+.1f} min",
            ha="right",
            va="bottom",
            color=color,
            weight="bold",
            bbox=dict(facecolor=PAPER, edgecolor="none", pad=1),
        )
    right.set_xlim(-9, 13)
    right.set_xticks([-8, -4, 0, 4, 8, 12])
    right.set_ylim(-0.45, 3.85)
    right.set_yticks([])
    right.set_xlabel("Early (−) or late (+) relative to a constant period  /  min")
    fig.text(
        0.079,
        0.13,
        "The speed estimate uses the eclipse times, Gaia’s sky orbit and\nan example inner pair of two solar masses with mass ratio 0.5.",
        fontsize=10.2,
        color=MUTED,
        linespacing=1.5,
    )
    fig.text(
        0.589,
        0.13,
        "The dashed line uses the delay fitted to TESS. The bars span\nforecasts omitting one block of Gaia spectra at a time.",
        fontsize=10.2,
        color=MUTED,
        linespacing=1.5,
    )
    caption(
        fig,
        "The first cut removes nine spectra flagged for deblending. The next two rows omit extreme measurements by design.\n"
        "A blend could make a line broader on precisely these dates. Losing the signal after removing them shows how much the spectral interpretation depends on them.",
    )
    return fig


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=ROOT / "figures")
    save(figure(), parser.parse_args().out / "three-visits.png")
