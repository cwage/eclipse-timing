"""Show the native iron samples and all 29 separate velocity searches."""

import argparse
from pathlib import Path

import numpy as np

from .core import PRIMARY, RESULTS, ROOT, C, table, targets
from .figures import INK, MUTED, ORANGE, PAPER, TEAL, caption, save, start, years
from .hi_slow import setup
from .orbit import orbit


def iron(ax):
    d = table("hi-iron-flux", RESULTS)
    c = table("hi-iron-centres", RESULTS).query("variant=='raw' and omit==-1").set_index("group")
    ax.set_title("One iron feature, two groups of dates")
    for group, color, tag in [(-1, TEAL, "Lower"), (1, ORANGE, "Higher")]:
        q = d[(d.group == group) & (d.wave >= 869.0) & (d.wave <= 869.375)]
        ax.plot(
            q.wave,
            q.observed,
            lw=1.8,
            color=color,
            marker="o",
            markersize=5.5,
            mec=PAPER,
            mew=0.75,
            label=f"{tag}   ·   8 spectra",
        )
        r = c.loc[group]
        ax.scatter([r.centre_nm], [0.878], marker="^", s=74, fc=color, ec=PAPER, zorder=6)
        ax.plot([r.centre_nm] * 2, [0.882, 0.904], color=color, lw=1.25, ls=":")
    x, y = c.loc[-1, "centre_nm"], c.loc[1, "centre_nm"]
    delta = C * np.log(y / x)
    ax.annotate("", (x, 1.047), (y, 1.047), arrowprops=dict(arrowstyle="<->", color=INK, lw=1.3))
    ax.text((x + y) / 2, 1.051, f"{delta:.1f} km/s", ha="center", weight="bold", fontsize=11)
    ax.set(
        xlim=(868.995, 869.38),
        ylim=(0.872, 1.068),
        xticks=np.arange(869.0, 869.39, 0.05),
        yticks=[0.9, 0.95, 1.0, 1.05],
        xlabel="Wavelength (nm)",
        ylabel="Light relative to the continuum",
    )
    ax.ticklabel_format(useOffset=False, axis="x")
    ax.grid(axis="y")
    ax.legend(
        frameon=False, loc="lower left", bbox_to_anchor=(-0.013, 0.014), fontsize=9.3, handlelength=1.3
    )


def visits(ax):
    tic = PRIMARY[0]
    s = setup(tic, source="calcium")
    v = table("hi-slow-visits", RESULTS)
    obs = v[(v.tic == tic) & (v.case == "base") & (v.fast == "none") & (v.limit == 120)]
    color = table("hi-iron-visits", RESULTS)
    if not np.array_equal(color.transit_id, obs.transit_id):
        raise ValueError("Changed order")
    t = np.linspace(s.t.min() - 48, s.t.max() + 56, 780)
    speed = s.gamma + s.B * orbit(targets().loc[tic], t)[1]
    ax.plot(years(t), speed, lw=2, color=MUTED, zorder=2)
    ax.set_title("A separate measurement on each date")
    x = years(obs.btjd.to_numpy())
    for j, y, g in zip(x, obs.observed, color.group, strict=True):
        col = {-1: TEAL, 1: ORANGE, 0: INK}[g]
        high = y > 64
        low = y < -5
        if high or low:
            val = 61.5 if high else -2.5
            ax.scatter(j, val, color=col, s=48, marker="^" if high else "v", lw=0, zorder=5)
            ax.text(
                j,
                val + (2.5 if high else -3.3),
                f"{y:+g}".replace("-", "−"),
                ha="center",
                va="bottom" if high else "top",
                color=col,
                fontsize=9.5,
                weight="bold",
            )
        else:
            ax.scatter(j, y, color=col, s=55, lw=0.9, edgecolors=PAPER, zorder=5)
    ax.set(
        xlim=(years(t[:1])[0], years(t[-1:])[0]),
        ylim=(-12, 71),
        yticks=np.arange(0, 61, 15),
        xticks=[2015, 2016, 2017, 2018, 2019],
        xlabel="Year of Gaia observation",
        ylabel="Speed away from us (km/s)",
    )
    ax.grid(axis="y")
    ax.plot([2016.75, 2017.05], [48, 48], lw=2, color=MUTED)
    ax.text(
        2017.15, 48, "Prediction from\ncalcium lines", va="center", ha="left", color=MUTED, fontsize=10.2
    )


def figure():
    fig = start(
        14.3,
        7.9,
        "A line in the starlight moves",
        "TIC 360951739    /    The strong calcium lines predict a slow change in velocity. Much weaker lines follow it over four years.",
    )
    iron(fig.add_axes([0.075, 0.30, 0.397, 0.467]))
    visits(fig.add_axes([0.573, 0.30, 0.382, 0.467]))
    fig.text(0.075, 0.166, "The predicted shift was 34.3 km/s.", weight="bold", fontsize=11.7)
    fig.text(0.573, 0.166, "22 of 29 are within 10 km/s of the curve.", weight="bold", fontsize=11.7)
    caption(
        fig,
        "Left, averages of measured light at the original wavelengths. Calcium sets the groups. Small triangles mark the fitted centres.\nRight, all 29 spectra searched individually outside the calcium bands. Colours match the groups at left. Labels give speeds off scale.\nESA / Gaia / DPAC    •    Gaia DR4 RVS    •    One narrow PHOENIX template, searched from −120 to +120 km/s. Some individual fits miss badly.",
    )
    return fig


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out", type=Path, default=ROOT / "figures")
    save(figure(), p.parse_args().out / "hi-iron.png")
