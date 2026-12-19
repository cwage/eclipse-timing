"""The curvature measured by K2 and TESS and its dependence on the Gaia velocity data."""

import argparse
from pathlib import Path

import numpy as np
from astropy.time import Time
from matplotlib.ticker import FuncFormatter

from .core import BJD0, RESULTS, ROOT, table, targets
from .figures import INK, MUTED, ORANGE, PAPER, TEAL, caption, save, start, years
from .hi_fetch import TIC
from .hi_leverage import nominal
from .orbit import design


def date(x):
    return Time(x + BJD0, format="jd", scale="tdb").datetime.strftime("%b %Y")


def name(r):
    if r.omitted < 0:
        return "All 31 velocities"
    a, b = date(r.first_omitted), date(r.last_omitted)
    return a if a == b else a + " – " + b


def figure():
    o = targets().loc[TIC]
    n, y = nominal()
    x = np.linspace(n[0], n[2], 401)
    grid = years(o.epoch_btjd + o.inner_days * x)
    t = years(o.epoch_btjd + o.inner_days * n)
    d = table("hi-three-omissions", RESULTS)
    d = d[(d.estimator == "pipeline") & ~d.harmonic]
    r = d[d.omitted == -1].iloc[0]
    z = design(o, x)[:, 2] * r.scale
    delay = z - np.interp(x, x[[0, -1]], z[[0, -1]])
    shift = y - np.interp(n, n[[0, 2]], y[[0, 2]])
    fig = start(
        14.0,
        7.4,
        "The 2021 eclipses came two minutes early",
        "TIC 350100733     /     Set a constant-period clock with K2 in 2017 and TESS in 2023. Check it against TESS in 2021.",
    )
    ax = fig.add_axes([0.08, 0.251, 0.412, 0.505])
    ax.set_title("One season tests the prediction", fontsize=12, pad=17)
    ax.axhline(0, color=ORANGE, lw=2)
    ax.plot(grid, delay, color=TEAL, lw=2.5)
    ax.scatter(t, shift, s=[68, 100, 68], c=INK, edgecolors=PAPER, lw=1.1, zorder=5)
    ax.set(
        xticks=np.arange(2018, 2024),
        xlim=(2017.14, 2024.25),
        ylim=(-271, 201),
        yticks=np.arange(-240, 181, 60),
        ylabel="Seconds relative to the constant clock",
    )
    ax.grid(axis="y", alpha=0.65)
    ax.text(t[0], -22, "K2", va="top", ha="center", size=10, weight="bold")
    ax.text(t[2], -22, "TESS", va="top", ha="center", size=10, weight="bold")
    ax.text(2019.1, 153, "With Gaia velocities", color=TEAL, ha="center", size=10, weight="bold")
    ax.text(2021.15, 20, "Constant period", color=ORANGE, ha="center", size=10, weight="bold")
    ax.annotate(
        "TESS in 2021\n122 s early",
        (t[1], shift[1]),
        xytext=(2023.05, -212),
        color=INK,
        ha="center",
        size=10,
        weight="bold",
        arrowprops=dict(arrowstyle="-", color=INK, shrinkB=6),
    )
    ax.text(
        0.015, -0.16, "Earlier eclipses fall below zero.", transform=ax.transAxes, size=9.5, color=MUTED
    )
    b = fig.add_axes([0.689, 0.251, 0.226, 0.505])
    b.set_title("Which Gaia dates matter?", pad=17, fontsize=12)
    ys = np.arange(len(d))[::-1]
    ys[0] += 1
    b.axvline(0, color=ORANGE, lw=1.6)
    b.axvline(r.observed_s, c=INK, lw=1.35, ls="--")
    b.set_yticks(ys, [name(v) for v in d.itertuples()], fontsize=9.4)
    b.get_yticklabels()[0].set_weight("bold")
    b.set(xlim=(-266, 79), ylim=(-0.85, 7.8), xticks=[-240, -180, -120, -60, 0, 60])
    b.grid(axis="y", alpha=0.6)
    b.xaxis.set_major_formatter(FuncFormatter(lambda v, _: str(int(v)).replace("-", "−")))
    for j, (yy, value) in enumerate(zip(ys, d.predicted_s, strict=True)):
        c = ORANGE if value > 0 else TEAL
        b.scatter([value], [yy], s=76 if j == 0 else 47, c=c, zorder=3, edgecolor=PAPER, lw=1)
        shift_left = -70 < value < 0
        b.text(
            value - 13 if shift_left else value + 14,
            yy,
            f"{value:+.0f}".replace("-", "−"),
            ha="right" if shift_left else "left",
            va="center",
            fontsize=9.4,
            color=c,
            weight="bold",
            bbox=dict(facecolor=PAPER, pad=0.4, edgecolor="none"),
        )
    b.text(-257, 6.05, "Dates left out", color=MUTED, size=9.6, va="center", ha="right")
    b.text(
        r.observed_s,
        6.03,
        "Measured −122",
        color=INK,
        size=9,
        va="center",
        ha="center",
        bbox=dict(facecolor=PAPER, pad=1.7, edgecolor="none"),
    )
    b.text(
        0.5,
        -0.16,
        "Predicted 2021 offset (seconds)",
        transform=b.transAxes,
        size=9.5,
        color=MUTED,
        ha="center",
    )
    caption(
        fig,
        "The two endpoints set the clock. The green curve comes from Gaia’s orbit and velocities. Only the middle dot tests it.\n"
        "Dropping six velocities from 2019 reverses the predicted sign. The measured 2021 timing depends only on the light curves.",
    )
    return fig


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out", type=Path, default=ROOT / "figures")
    args = p.parse_args()
    save(figure(), args.out / "hi-three.png")
