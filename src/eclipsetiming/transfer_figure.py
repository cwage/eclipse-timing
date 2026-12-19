"""Compare Gaia line broadening and TESS eclipse times with Gaia-only fitted component speeds."""

import argparse
from pathlib import Path

import numpy as np
from matplotlib.lines import Line2D

from .core import DERIVED, PRIMARY, RESULTS, ROOT, table
from .figures import INK, MUTED, ORANGE, PAPER, TEAL, caption, save, start


def figure():
    fig = start(
        14.4,
        9.0,
        "Can Gaia predict when an eclipse runs late?",
        "A model with two moving spectra predicts changes in the width of the lines and the arrival times of eclipses.",
    )
    d = table("profile-sectors", RESULTS)
    widths = table("profile-width-predictions", RESULTS)
    broad = table("gaia-width", DERIVED)
    fits = table("profile-timing", RESULTS)
    for j, tic in enumerate(PRIMARY):
        y = 0.560 - j * 0.37
        left = fig.add_axes([0.084, y, 0.287, 0.241])
        right = fig.add_axes([0.486, y, 0.457, 0.241])
        observed = widths[
            (widths.tic == tic)
            & (widths.model == "outer")
            & (widths["mask"] == "all")
            & (widths.power == 2)
        ]
        g = observed.merge(broad, on=["tic", "transit_id"], validate="one_to_one")
        left.set_title(f"TIC {tic}    /    {len(g)} Gaia spectra", fontsize=12)
        left.set_ylabel("Gaia broadening  (km/s)")
        left.grid(axis="y")
        speed = abs(g.gap.to_numpy())
        left.errorbar(
            speed,
            g.vbroad,
            yerr=g.vbroad_error,
            ls="",
            marker="o",
            ms=5.5,
            color=INK,
            mec=PAPER,
            mew=0.6,
            ecolor=MUTED,
            elinewidth=0.9,
            capsize=2,
        )
        left.set_xlim(-2, 105 if j == 0 else 145)
        left.set_ylim((15, 113) if j == 0 else (30, 222))
        left.set_xticks(np.arange(0, 101 if j == 0 else 141, 20))
        if j == 0:
            left.set_yticks([20, 40, 60, 80, 100])
        else:
            left.set_yticks([40, 80, 120, 160, 200])
        rows = d[(d.tic == tic) & (d["mask"] == "all") & (d.kind == "deep")]
        a = rows[rows.model == "outer"].set_index("sector")
        b = rows[rows.model == "one"].set_index("sector").loc[a.index]
        pos = np.arange(len(a))
        timing = fits[(fits.tic == tic) & (fits["mask"] == "all") & (fits.kind == "deep")].set_index(
            "model"
        )
        one = timing.loc["one", "gaia_rms_s"]
        two = timing.loc["outer", "gaia_rms_s"]
        right.set_title(
            f"{len(a)} TESS visits    /    Timing error with one spectrum {one:.0f} s, with two {two:.0f} s",
            fontsize=11.6,
        )
        right.grid(axis="y")
        right.axhline(0, lw=0.95, color=MUTED)
        right.set_xticks(pos, a.index.astype(str))
        right.set_xlim(-0.55, len(a) - 0.45)
        right.set_ylim((-15.3, 11.65) if j == 0 else (-7.5, 7.8))
        right.set_ylabel("Early (−) or late (+)  /  min")
        shade = 0
        for group in np.unique(a.season):
            i = pos[a.season == group]
            if shade:
                right.axvspan(i[0] - 0.5, i[-1] + 0.5, facecolor=MUTED, alpha=0.055, lw=0, zorder=0)
            shade = 1 - shade
        m = a.linear_error_s.to_numpy() / 60
        single = m - b.gaia_error_s.to_numpy() / 60
        double = m - a.gaia_error_s.to_numpy() / 60
        right.vlines(pos, single, double, color=MUTED, lw=0.95, alpha=0.65, zorder=1)
        right.scatter(pos, single, color=ORANGE, marker="x", s=65, lw=1.9, zorder=2)
        right.scatter(pos, double, ec=TEAL, fc=PAPER, marker="o", s=115, lw=2, zorder=3)
        right.scatter(pos, m, color=INK, ec=PAPER, linewidth=0.65, s=32, zorder=4)
        if j == 1:
            left.set_xlabel("Predicted speed difference  (km/s)")
            right.set_xlabel("TESS sector in observation order")
    key = [
        Line2D([], [], ls="none", marker="o", ms=6, color=INK, label="TESS measurement"),
        Line2D([], [], ls="none", marker="x", ms=8, mew=1.9, color=ORANGE, label="One moving spectrum"),
        Line2D(
            [], [], ls="none", marker="o", ms=10, mew=2, mec=TEAL, mfc=PAPER, label="Two moving spectra"
        ),
    ]
    fig.legend(
        handles=key,
        loc="center",
        bbox_to_anchor=(0.714, 0.87),
        ncol=3,
        frameon=False,
        columnspacing=1.6,
        fontsize=10.2,
    )
    fig.text(0.084, 0.862, "Line width vs. the predicted speed gap", color=MUTED, fontsize=11.1)
    caption(
        fig,
        "Left    Gaia’s own broadening and quoted errors on valid visits. Each predicted speed gap omits that block of spectra.\n"
        "Right    Each dot is the median deep eclipse time relative to a constant clock. Gaia sets the delay. The other TESS seasons set the short period and epoch.",
    )
    return fig


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=ROOT / "figures")
    save(figure(), parser.parse_args().out / "transfer.png")
