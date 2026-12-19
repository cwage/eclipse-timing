"""Render the local research figures from tabular data and measured pixel values."""

import argparse
from io import BytesIO
from pathlib import Path

import matplotlib as mpl
import numpy as np
import pandas as pd
from astropy.time import Time
from matplotlib import pyplot as plt
from matplotlib.patches import Circle

from .core import BJD0, DAY, DERIVED, PRIMARY, RESULTS, ROOT, table, targets
from .orbit import design, summaries
from .predictions import ephemerides, fits

mpl.use("Agg")

PAPER = "#F8F8F5"
INK = "#182E40"
MUTED = "#486172"
GRID = "#D6DFE2"
TEAL = "#00796E"
ORANGE = "#C45A23"
mpl.rcParams.update(
    {
        "font.size": 10,
        "font.family": "DejaVu Sans",
        "text.color": INK,
        "axes.labelcolor": MUTED,
        "axes.edgecolor": GRID,
        "xtick.color": MUTED,
        "ytick.color": MUTED,
        "axes.spines.left": False,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.facecolor": PAPER,
        "figure.facecolor": PAPER,
        "axes.titlelocation": "left",
        "xtick.major.size": 0,
        "ytick.major.size": 0,
        "axes.titleweight": "bold",
        "axes.titlepad": 12,
        "axes.labelpad": 6,
        "axes.axisbelow": True,
        "grid.linewidth": 0.7,
        "grid.color": GRID,
    }
)


def start(w, h, title, subtitle):
    fig = plt.figure(figsize=(w, h))
    fig.text(0.064, 0.955, title, fontsize=21, weight="bold", va="top")
    fig.text(0.065, 0.955 - 0.48 / h, subtitle, fontsize=11.3, color=MUTED, va="top")
    return fig


def caption(fig, text):
    fig.text(0.065, 0.03, text, color=MUTED, fontsize=9.6, va="bottom", linespacing=1.55)


def years(btjd):
    return Time(np.asarray(btjd) + BJD0, format="jd", scale="tdb").decimalyear


def timing():
    fig = start(
        13.6,
        8.7,
        "When do the eclipses arrive?",
        "The dark dots show TESS eclipse times. The curve uses the shape of the orbit Gaia measured on the sky.",
    )
    events = table("events", DERIVED)
    scores = table("sectors", RESULTS)
    future = table("predictions-2027", RESULTS)
    stars = targets()
    for j, tic in enumerate(PRIMARY):
        o = stars.loc[tic]
        y = 0.541 - j * 0.367
        d = scores[scores.tic == tic]
        mt = summaries(events, tic)
        left = fig.add_axes([0.075, y, 0.527, 0.267])
        right = fig.add_axes([0.697, y, 0.264, 0.267])
        dates = years(mt.btjd)
        linear, _ = fits(o, events)
        point = (mt.offset.to_numpy() - design(o, mt.cycle)[:, :2] @ linear) / 60
        n = np.arange(np.floor(mt.cycle.min()) - 24, (4770 - o.epoch_btjd) / o.inner_days, 3)
        curve = ephemerides(o, n, events)
        x = years(curve.btjd_orbit)
        model = curve.shift_s.to_numpy() / 60
        end = np.searchsorted(x, dates[-1])
        left.set_title(f"TIC {tic}     /     {o.inner_days * 24:.2f} h per orbit", fontsize=12.5)
        left.set(
            xticks=range(2019, 2029),
            yticks=[-10, -5, 0, 5, 10, 15],
            xlim=(2018.8, 2028.18),
            ylim=(-12, 18),
            ylabel="Minutes late (+) or early (−)",
        )
        left.grid(axis="y")
        left.axhline(0, color=MUTED, lw=1, alpha=0.7)
        left.plot(x[: end + 1], model[: end + 1], color=TEAL, lw=2.2)
        left.plot(x[end:], model[end:], color=TEAL, lw=1.8, ls=(0, (3, 2)))
        left.scatter(dates, point, s=57, facecolor=INK, edgecolor=PAPER, linewidth=1, zorder=4)
        q = future[(future.tic == tic) & (future.planned_sector > 0)]
        middle = np.median(years(q.btjd_orbit))
        offset = q.shift_s.median() / 60
        left.scatter(middle, offset, marker="D", s=64, facecolor=PAPER, edgecolor=TEAL, lw=1.8, zorder=5)
        text_xy = (middle - 0.21, offset + 7.4) if j == 0 else (middle - 0.28, -6.9)
        left.annotate(
            f"S{int(q.planned_sector.iloc[0])} forecast\n{offset:+.1f} min",
            xy=(middle, offset),
            xytext=text_xy,
            fontsize=9.3,
            va="center",
            color=TEAL,
            ha="right",
            arrowprops=dict(arrowstyle="-", color=TEAL, shrinkB=6, lw=0.9),
        )
        if j == 0:
            left.annotate(
                "S100",
                xy=(dates[-1], point[-1]),
                xytext=(-12, -4),
                textcoords="offset points",
                ha="right",
                va="center",
                color=INK,
                fontsize=9.3,
            )
        right.set_title("Absolute error by sector", fontsize=12.5)
        yy = np.arange(len(d))
        hi = d.fixed_error_s.abs().to_numpy()
        lo = d.gaia_error_s.abs().to_numpy()
        right.hlines(yy, lo, hi, color="#B5C4C8", lw=2)
        right.scatter(hi, yy, c=ORANGE, s=38, marker="s", label="Constant period", zorder=3)
        right.scatter(lo, yy, c=TEAL, s=40, label="With Gaia", zorder=4)
        right.set(
            yticks=yy,
            yticklabels=[f"S{z}" for z in d.sector],
            ylim=(len(yy) - 0.5, -0.5),
            xlim=(-18, 760),
            xticks=[0, 180, 360, 540, 720],
        )
        right.tick_params(axis="y", labelsize=9.5)
        right.grid(axis="x")
        if j:
            right.set_xlabel("Seconds")
            left.set_xlabel("Year")
        else:
            right.legend(
                loc="upper right", frameon=False, fontsize=9.4, handlelength=1, handletextpad=0.5
            )
    caption(
        fig,
        "Left   •   Deep eclipse times relative to a constant period fitted to all sectors. Each dot is a sector median. Dashes show extrapolation.\n"
        "Right   •   Each prediction uses the other seasons only. Nearby sectors were held out together. The two stars were selected for follow-up.",
    )
    return fig


def fields():
    fig = start(
        13.6,
        10.6,
        "Where does the light disappear?",
        "Each row shows the same 13 × 13 TESS pixels three ways, alongside the brightness over one orbit.",
    )
    stamps = table("stamps", DERIVED)
    stars = targets()
    events = table("events", DERIVED)
    size = 1.60
    for x, title in [
        (0.067, "One exposure"),
        (0.209, "Deep dip"),
        (0.351, "Shallow dip"),
        (0.528, "Light through one orbit"),
    ]:
        fig.text(x, 0.853, title, fontsize=12, weight="bold")
    with (
        np.load(DERIVED / "stamps.npz", allow_pickle=False) as maps,
        np.load(DERIVED / "curves.npz", allow_pickle=False) as curves,
    ):
        for j, info in enumerate(stamps.itertuples()):
            tic, sec = info.tic, info.sector
            o = stars.loc[tic]
            y = 0.673 - 0.183 * j
            for x, kind in [(0.067, "single"), (0.209, "deep"), (0.351, "shallow")]:
                ax = fig.add_axes([x, y, size / 13.6, size / 10.6])
                pixels = maps[f"t{tic}_{kind}"]
                if pixels.shape != (13, 13):
                    raise ValueError("Unexpected stamp size")
                stretch = 0.035 if kind == "single" else 0.18
                image = np.arcsinh(pixels / (np.max(pixels) * stretch))
                ax.imshow(
                    image,
                    origin="lower",
                    cmap="magma",
                    vmin=-0.19,
                    vmax=np.arcsinh(1 / stretch),
                    interpolation="nearest",
                )
                ax.add_patch(
                    Circle((info.x, info.y), 2.5, facecolor="none", edgecolor="#7BF8EA", linewidth=1.1)
                )
                ax.set_axis_off()
            ax = fig.add_axes([0.53, y + 0.006, 0.417, size / 10.6 - 0.017])
            t, f = curves[f"t{tic}_s{sec}"][:, :2].T
            mid = summaries(events, tic).loc[sec, "offset"] / DAY
            phase = ((t - o.epoch_btjd - mid) / o.inner_days + 0.18) % 1 - 0.18
            yy = 100 * (f / np.median(f) - 1)
            frame = pd.DataFrame(dict(x=phase, y=yy))
            folded = frame.groupby(np.floor((phase + 0.18) * 220)).median()
            ax.axhline(0, color=GRID, zorder=0)
            ax.scatter(phase, yy, c="#7894AC", s=1.6, lw=0, alpha=0.22)
            ax.scatter(folded.x, folded.y, c=TEAL, s=9, linewidth=0)
            ax.set_xlim(-0.18, 0.82)
            lower, upper = np.quantile(yy, [0.0005, 0.9995])
            ax.set_ylim(min(-3, lower - 0.2), max(1.55, upper + 0.35))
            ax.set_xticks([0, 0.25, 0.5, 0.75])
            ax.grid(axis="y")
            ax.tick_params(axis="both", labelsize=9)
            ax.set_ylabel("Flux change (%)", fontsize=9.5)
            ax.text(
                0.02,
                0.935,
                f"TIC {tic}   ·   S{sec}",
                transform=ax.transAxes,
                va="top",
                size=10.2,
                weight="bold",
                bbox=dict(boxstyle="round,pad=.13", facecolor=PAPER, edgecolor="none", alpha=0.88),
            )
            if j == 3:
                ax.set_xlabel("Fraction of the orbit from the deep eclipse", size=10)
    caption(
        fig,
        "Cyan circle   •   2.5-pixel aperture at the Gaia position. Each left-hand image is a single sky-subtracted exposure outside eclipse.\n"
        "Middle pair   •   Median fitted light loss per pixel, with separate contrast stretches. Right   •   Samples and binned medians, zoomed to show the dips.",
    )
    return fig


def wasp():
    fig = start(
        13.6,
        6.65,
        "HD 108526 in the SuperWASP archive",
        "How well do TESS eclipse times and Gaia’s orbit predict the earlier dips in 2006–08?",
    )
    a = fig.add_axes([0.08, 0.28, 0.385, 0.445])
    b = fig.add_axes([0.63, 0.28, 0.324, 0.445])
    profiles = table("wasp-profiles", RESULTS)
    archive = table("archive-photometry", DERIVED)
    n = profiles.night.value_counts().idxmax()
    series = archive[archive.source == "WASP"]
    points = profiles[profiles.night == n].merge(series, on="btjd", validate="one_to_one")
    angular = (points.linear_min - points.wide_min).median()
    x = points.linear_min.to_numpy()
    y = (10 ** (-0.4 * points.dmag.to_numpy()) - 1) * 100
    date = Time(points.btjd.mean() + BJD0, format="jd", scale="tdb").strftime("%d %b %Y")
    a.set_title(f"{date}    /    {len(points)} exposures", fontsize=12.2)
    a.scatter(x, y, c=INK, s=17, alpha=0.75, linewidth=0)
    a.axvline(0, color=ORANGE, lw=1.7, ls="--", label="Constant period")
    a.axvline(angular, color=TEAL, lw=1.7, label="With Gaia")
    a.set(
        xlabel="Minutes from the constant-period prediction",
        ylabel="Flux relative to camera median (%)",
        xticks=np.arange(-180, 181, 60),
        xlim=(-215, 215),
        ylim=(min(y) - 0.39, max(y) + 0.27),
    )
    a.grid(axis="y")
    a.legend(loc="lower left", frameon=True, fontsize=9.2, facecolor=PAPER, edgecolor="none")
    trial = table("wasp-sensitivity", RESULTS)
    trial = trial[(trial.setting == "slope") & (trial.year == "all")].set_index("series")
    trial = trial.loc[["corrected", "matched_raw", "raw"]]
    b.set_title("Observed shift from each prediction", fontsize=12.2)
    b.axvline(0, color=MUTED, ls="--", lw=1.2, zorder=1)
    for y0, key, color, marker, label in [
        (-0.14, "linear", ORANGE, "s", "Constant period"),
        (0.14, "wide", TEAL, "o", "With Gaia"),
    ]:
        x = trial[key + "_min"].to_numpy()
        err = np.array([x - trial[key + "_lo"].to_numpy(), trial[key + "_hi"].to_numpy() - x])
        b.errorbar(
            x,
            np.arange(3) + y0,
            xerr=err,
            fmt=marker,
            color=color,
            capsize=3,
            lw=1.7,
            ms=6.5,
            label=label,
        )
        for j, v in enumerate(x):
            b.text(
                trial[key + "_hi"].iloc[j] + 0.85,
                j + y0,
                f"{v:+g}",
                color=color,
                va="center",
                fontsize=10,
            )
    b.set(
        yticks=np.arange(3),
        yticklabels=["Corrected\n21 nights", "Raw, matched\n21 nights", "Raw, all usable\n23 nights"],
        ylim=(2.52, -0.52),
        xlim=(-12, 21.9),
        xticks=np.arange(-10, 21, 5),
        xlabel="Minutes late (+) or early (−)",
    )
    b.grid(axis="x")
    caption(
        fig,
        "Left   •   The best sampled night, with two predicted centres. Right   •   Fitted shifts with central 95% ranges from resampling nights.\n"
        "Raw and corrected reductions share exposures. These checks followed the initial analysis. The predictions rely on just four TESS sectors.",
    )
    return fig


def spectroscopy():
    from .spectra import Spectra, ca_velocity

    fig = start(
        13.6,
        8.45,
        "Two measurements of the short orbit",
        "The measured velocity rises and falls on the same schedule as the eclipses in each system.",
    )
    stars = targets()
    for j, tic in enumerate(PRIMARY):
        o = stars.loc[tic]
        sp = Spectra.load(tic)
        q = ((sp.t - o.epoch_btjd) / o.inner_days) % 1
        ax = fig.add_axes([0.076 + j * 0.475, 0.545, 0.396, 0.261])
        ax.set_title(f"TIC {tic}     /     {len(q)} Gaia visits", fontsize=12.1)
        for c, v, m, label in [
            (INK, sp.v, "o", "Gaia velocity"),
            (ORANGE, ca_velocity(sp.flux), "x", "Calcium cores"),
        ]:
            ax.scatter(q, v, c=c, marker=m, label=label, s=30, linewidths=1.3)
        ax.set(
            xlim=(-0.02, 1.02),
            xticks=[0, 0.25, 0.5, 0.75, 1],
            xlabel="Fraction of the TESS period from primary eclipse",
        )
        if j == 0:
            ax.set_ylabel("Radial velocity (km/s)")
            ax.legend(loc="upper left", fontsize=9.3, frameon=False, ncols=1, handlelength=0.95)
        ax.grid(axis="both")
    d = table("rave-profiles", RESULTS)
    fig.text(0.075, 0.397, "TIC 360951739    /    RAVE, 27 May 2012", fontsize=12.1, weight="bold")
    for k, lab in enumerate(["8498 Å", "8542 Å", "8662 Å"]):
        ax = fig.add_axes([0.076 + 0.318 * k, 0.167, 0.261, 0.19])
        g = d[(d.line == k) & (d.model == "co")]
        ax.errorbar(
            g.velocity,
            g.flux,
            yerr=g.err,
            c=INK,
            fmt="o",
            ms=3.4,
            elinewidth=0.65,
            ecolor="#A2B2B9",
            label="RAVE",
        )
        for name, c, ls, label in [
            ("co", TEAL, "-", "One centre"),
            ("slow", ORANGE, "--", "Two centres"),
        ]:
            group = d[(d.line == k) & (d.model == name)]
            ax.plot(group.velocity, group.predicted, c=c, ls=ls, lw=2, label=label)
        ax.set(ylim=(0.54, 1.07), xlim=(-230, 230), xticks=[-200, -100, 0, 100, 200])
        ax.text(
            0.98, 0.045, lab, transform=ax.transAxes, color=MUTED, va="bottom", ha="right", fontsize=9.5
        )
        if k == 0:
            ax.set_ylabel("Normalized flux")
            ax.legend(loc="lower left", frameon=False, fontsize=8.9, handlelength=1.6, labelspacing=0.32)
        if k == 1:
            ax.set_xlabel("Position in line (km/s from laboratory wavelength on the supplied grid)")
        ax.grid(axis="y")
    caption(
        fig,
        "Top   •   Both estimates use the same Gaia spectra. Each search recovered the short period without being given the TESS value.\n"
        "Bottom   •   Shapes transferred from Gaia with a free wavelength shift and local continua. The one-centre fit does better on all three RAVE lines.",
    )
    return fig


def save(fig, path):
    """Never overwrite a figure. A second run must reproduce the original bytes."""
    buffer = BytesIO()
    fig.savefig(buffer, dpi=165, format="png", metadata={"Software": "eclipse-timing"})
    plt.close(fig)
    payload = buffer.getvalue()
    path.parent.mkdir(parents=True, exist_ok=True)
    if path.exists() and path.read_bytes() == payload:
        print(path.name, "verified")
        return
    with path.open("xb") as stream:
        stream.write(payload)
    print(path.name, "created")


def main():
    figures = {"timing": timing, "fields": fields, "wasp": wasp, "spectra": spectroscopy}
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out", type=Path, default=ROOT / "figures")
    p.add_argument("--only", choices=list(figures))
    args = p.parse_args()
    for name, make in figures.items():
        if args.only is None or name == args.only:
            save(make(), args.out / f"{name}.png")


if __name__ == "__main__":
    main()
