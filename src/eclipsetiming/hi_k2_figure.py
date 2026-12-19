"""An actual K2 image, a few eclipses and the complete comparison of times."""

import argparse
from pathlib import Path

import numpy as np
from matplotlib.colors import AsinhNorm

from .core import RESULTS, ROOT, table, targets
from .figures import INK, ORANGE, PAPER, TEAL, caption, save, start
from .hi_fetch import TIC
from .hi_k2 import BJD0, FIRST, ZERO, read

T0 = FIRST + (ZERO - BJD0)


def figure():
    d = read()
    o = targets().loc[TIC]
    t = d["t"]
    f = d["flux"] / np.median(d["flux"])
    records = table("hi-k2-events", RESULTS)
    deep = records[(records.method == "sap") & (records.phase == 0)]
    model = table("hi-k2-predictions", RESULTS)
    selected = deep.loc[(deep.offset_s - deep.offset_s.median()).abs().idxmin()]
    i = np.argmin(abs(t - selected.btjd))
    fig = start(
        13.6,
        9.15,
        "Kepler saw this pair eclipse four years before TESS",
        "EPIC 248817572   /   TIC 350100733      ·      Kepler K2, campaign 14      ·      1 June – 19 August 2017",
    )
    field = fig.add_axes([0.067, 0.553, 0.18, 0.261])
    field.set_title("One K2 exposure", fontsize=11)
    img = np.ma.array(d["pixels"][i], mask=~d["allpix"])
    field.set_facecolor("#102433")
    field.imshow(
        img, norm=AsinhNorm(linear_width=350), origin="lower", cmap="magma", interpolation="nearest"
    )
    field.contour(d["mask"].astype(float), levels=[0.5], linewidths=0.9, colors=["#68e9cf"])
    field.set(xticks=[], yticks=[])
    field.set_xlabel("81 pixels in the aperture", size=9)
    z = fig.add_axes([0.316, 0.553, 0.61, 0.261])
    z.set_title("Three deep eclipses in four days", fontsize=11)
    dt = t - selected.btjd
    chosen = (dt >= -2) & (dt <= 2)
    origin = selected.btjd - T0
    z.scatter(t[chosen] - T0, 100 * f[chosen], s=10, c=INK, linewidths=0)
    z.scatter(t[i] - T0, 100 * f[i], facecolor=PAPER, edgecolor=TEAL, lw=1.8, s=63, zorder=4)
    z.annotate(
        "Exposure at left",
        (t[i] - T0, 100 * f[i]),
        xytext=(25, -4),
        textcoords="offset points",
        arrowprops=dict(arrowstyle="-", color=TEAL, shrinkB=6),
        color=TEAL,
        fontsize=9,
        va="center",
    )
    z.set(
        xlabel="Days since the start of the campaign",
        ylabel="Brightness (% of median)",
        xlim=(origin - 2, origin + 2),
        ylim=(min(100 * f[chosen]) - 0.75, max(100 * f[chosen]) + 0.5),
    )
    z.grid(axis="y")
    ax = fig.add_axes([0.08, 0.17, 0.702, 0.267])
    ax.set_title(f"Arrival times of all {len(deep)} well-sampled deep eclipses", fontsize=11)
    ax.grid(axis="y")
    ax.set(
        xlim=(0, 80),
        ylim=(-0.3, 12.7),
        yticks=np.arange(0, 13, 3),
        xlabel="Days since the start of the campaign",
        ylabel="Minutes after reference",
    )
    for key, color, name in [
        ("pipeline", TEAL, "TESS + Gaia velocities"),
        ("linear", ORANGE, "TESS, constant period"),
    ]:
        m = model[model.model == key]
        x = o.epoch_btjd + m.cycle * o.inner_days - T0
        ax.plot(x, m.offset_s / 60, c=color, lw=2.4)
        ax.text(81, m.offset_s.iloc[-1] / 60, name, color=color, size=10, va="center", weight="bold")
    ax.scatter(
        deep.btjd - T0, deep.offset_s / 60, c=INK, edgecolors=PAPER, linewidths=0.7, s=35, zorder=3
    )
    ax.text(81, 5.2, "●   Measured by K2", color=INK, fontsize=10, weight="bold", va="center")
    caption(
        fig,
        "Both predictions used three later TESS visits. Gaia velocities set the size of a light travel delay in the green prediction.\n"
        "The K2 observations were withheld. The fitted centres drift within the run, and neighbouring eclipses can share the same bias.",
    )
    return fig


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out", type=Path, default=ROOT / "figures")
    args = p.parse_args()
    save(figure(), args.out / "hi-k2.png")
