"""Display measured calcium profiles alongside the two separation models."""

import argparse
from pathlib import Path

import numpy as np
from astropy.time import Time
from matplotlib.lines import Line2D

from .core import BJD0, PRIMARY, RESULTS, ROOT, C, table
from .figures import GRID, INK, MUTED, ORANGE, PAPER, TEAL, caption, save, start
from .line_power import physics
from .spectra import CA, WAVE, Spectra


def stack(sp, j, center):
    """Average native bins from all three lines in 20 km/s bins for display."""
    speeds = C * (WAVE[None, :] / CA[:, None] - 1) - center
    velocity = np.arange(-240, 241, 20)
    flux = np.broadcast_to(sp.flux[j], speeds.shape)
    y = [np.nanmean(flux[(speeds >= k - 10) & (speeds < k + 10)]) for k in velocity]
    return velocity, np.array(y)


def figure():
    fig = start(
        14.25,
        8.85,
        "The calcium lines change width",
        "Gaia spectra taken at similar points in the short orbit can look quite different. The wider orbit helps predict when the lines spread out.",
    )
    d = table("line-powers", RESULTS)
    pairs = table("line-width-pairs", RESULTS)
    accepted = table("gaia-width-pairs", RESULTS)
    fit = table("line-width-scale", RESULTS)
    for row, tic in enumerate(PRIMARY):
        a = d[(d.window == 300) & (d.tic == tic)].reset_index(drop=True)
        q = pairs[pairs.tic == tic].sort_values("order")
        m = fit[
            (fit.tic == tic) & (fit.window == 300) & (~fit.moving) & (fit.variant == "width2")
        ].set_index("model")
        source = Spectra.load(tic)
        example, _ = physics(tic, RESULTS)
        y = 0.562 - row * 0.36
        left = fig.add_axes([0.078, y, 0.264, 0.216])
        middle = fig.add_axes([0.430, y, 0.209, 0.216])
        right = fig.add_axes([0.710, y, 0.237, 0.216])
        left.set_title(f"TIC {tic}    /    Two visits", fontsize=11.6)
        middle.set_title(f"Short motion only    /    {len(a)} visits", fontsize=11.2)
        right.set_title("With the wide orbit", fontsize=11.6)
        for ax in (left, middle, right):
            ax.grid(axis="y")
        left.set_xlim(-251, 251)
        left.set_xticks([-200, -100, 0, 100, 200])
        left.set_ylabel("Relative flux")
        left.set_ylim((0.62, 1.07) if row == 0 else (0.76, 1.06))
        left.set_yticks([0.7, 0.8, 0.9, 1.0] if row == 0 else [0.8, 0.9, 1.0])
        mark = {}
        for col, k in [("narrow_id", TEAL), ("wide_id", ORANGE)]:
            i = np.flatnonzero(source.transit == int(q[col].iloc[0])).item()
            if source.transit[i] != int(a.transit_id.iloc[i]):
                raise ValueError("Incorrect spectrum")
            mark[i] = k
            when = Time(source.t[i] + BJD0, format="jd", scale="tdb").utc.strftime("%d %b %Y")
            status = accepted[(accepted.tic == tic) & (accepted.order == 0)].iloc[0]
            if not status[col.removesuffix("_id") + "_valid"]:
                when += " *"
            v, flux = stack(source, i, a.center.iloc[i])
            left.plot(v, flux, color=k, lw=1.75, marker="o", ms=2.7, label=when)
        left.legend(
            frameon=True,
            facecolor=PAPER,
            edgecolor="none",
            framealpha=0.94,
            fontsize=8.8,
            loc="lower left",
            borderpad=0.35,
            handlelength=1.35,
        )
        for ax, x, model in [
            (middle, abs(a.u.to_numpy()) * example.K1, "short"),
            (right, abs(a.predicted_separation.to_numpy()), "illustration"),
        ]:
            xmax = ([54, 108] if ax == middle else [100, 140])[row]
            ax.set_xlim(-xmax * 0.03, xmax)
            ax.set_ylim([(38, 86), (48, 180)][row])
            ax.set_yticks(([40, 50, 60, 70, 80], [60, 90, 120, 150, 180])[row])
            slope = m.loc[model, "slope"]
            xx = np.linspace(0, x.max())
            yy = np.sqrt(m.loc[model, "intercept"] + slope * (xx / example.K1) ** 2)
            ax.plot(xx, yy, lw=2.0, color=MUTED, zorder=1)
            ax.scatter(x, a.width, color=INK, s=26, edgecolors=PAPER, lw=0.7, zorder=3)
            for n, j in enumerate(q.itertuples()):
                ids = [np.flatnonzero(source.transit == int(p)).item() for p in [j.narrow_id, j.wide_id]]
                ax.plot(
                    x[ids],
                    a.width.iloc[ids],
                    color=ORANGE if n == 0 else GRID,
                    lw=1.4 if n == 0 else 1.15,
                    zorder=2,
                    linestyle=(0, (3, 2)),
                )
            for j, color in mark.items():
                ax.scatter(x[j], a.width.iloc[j], s=80, color=color, edgecolor=PAPER, lw=1, zorder=4)
        middle.set_ylabel("Line width  (km/s)")
        if row == 1:
            left.set_xlabel("Speed from fitted centre  (km/s)")
            middle.set_xlabel("Model speed gap  (km/s)")
            right.set_xlabel("Model speed gap  (km/s)")
    key = [
        Line2D([], [], ls="none", marker="o", ms=6, color=INK, label="One spectrum"),
        Line2D([], [], ls=(0, (3, 2)), color=ORANGE, label="The two visits shown at left"),
        Line2D([], [], ls=(0, (3, 2)), color="#9EB3BC", label="Other matched visits"),
        Line2D([], [], color=MUTED, lw=2, label="Fitted width"),
    ]
    fig.legend(
        handles=key,
        loc="center",
        bbox_to_anchor=(0.5, 0.862),
        ncol=4,
        frameon=False,
        columnspacing=2.6,
        fontsize=10,
    )
    caption(
        fig,
        "Each trace averages three centred lines in 20 km/s bins. Dots show fitted Gaussian widths. Model gaps assume a two-solar-mass pair and use its fitted speed.\n"
        "* Gaia flagged the 28 Jan 2017 broadening for deblending. This first test keeps all spectra with valid velocities. The separate Gaia width test omits flagged visits.",
    )
    return fig


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=ROOT / "figures")
    save(figure(), parser.parse_args().out / "width.png")
