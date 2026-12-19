"""Display real Tesscut exposures and measured residuals at three selected positive deviations."""

import argparse
from pathlib import Path

import numpy as np
from matplotlib.lines import Line2D

from .core import DERIVED, RESULTS, ROOT, table
from .excess import TIC
from .figures import INK, MUTED, ORANGE, TEAL, caption, save, start


def figure():
    fig = start(
        14.3,
        9.1,
        "Three brief excesses near eclipse",
        "TIC 364112579    /    These visits have the largest positive departures from the usual light curve, relative to each visit’s scatter.",
    )
    maps = table("excess-maps", RESULTS)
    curves = table("excess-curves", RESULTS)
    report = table("excess-pixels", RESULTS)
    chosen = report[report.sign == 1].nlargest(3, "score")
    keys = [(0.063, "Exposure"), (0.181, "Eclipse loss"), (0.299, "Extra light")]
    for x, title in keys:
        fig.text(x + 0.052, 0.815, title, fontsize=11.3, weight="bold", ha="center")
    fig.legend(
        handles=[
            Line2D([], [], marker="o", ms=4, color=INK, lw=1, label="Our TESS aperture"),
            Line2D(
                [],
                [],
                marker="s",
                ms=3.8,
                color=ORANGE,
                lw=0.8,
                label="QLP aperture on the same exposures",
            ),
        ],
        frameon=False,
        ncol=2,
        bbox_to_anchor=(0.712, 0.828),
        loc="center",
        fontsize=10.25,
    )
    with (
        np.load(DERIVED / "excess-pixels.npz", allow_pickle=False) as stamps,
        np.load(DERIVED / "cohort-pixels.npz", allow_pickle=False) as fields,
    ):
        for i, p in enumerate(chosen.itertuples()):
            y = 0.61 - i * 0.223
            sec = p.sector
            key = f"s{sec}_bright"
            index = abs(stamps[key + "_light"][:, 0] - p.btjd).argmin()
            star = stamps[key + "_stamp"][index]
            deep = fields[f"t{TIC}_s{sec}_deep"]
            net = maps[maps.event == key].pivot(index="y", columns="x", values="value_e_s").to_numpy()
            for k, (data, (x, _)) in enumerate(zip([star, deep, net], keys, strict=True)):
                ax = fig.add_axes([x, y, 0.104, 0.164])
                if k < 2:
                    ax.imshow(
                        np.arcsinh(data / (data.max() / 30)),
                        origin="lower",
                        cmap="magma",
                        interpolation="nearest",
                        vmin=0,
                        vmax=np.arcsinh(30),
                    )
                else:
                    ax.imshow(
                        data,
                        origin="lower",
                        interpolation="nearest",
                        cmap="RdBu_r",
                        vmin=-abs(data).max(),
                        vmax=abs(data).max(),
                    )
                ax.set_axis_off()
            fig.text(
                0.064,
                y - 0.024,
                f"Sector {sec}    ·    BTJD {p.btjd:.4f}    ·    {p.light_ppt / 10:.2f}% excess",
                fontsize=10.1,
                color=INK,
                weight="bold",
            )
            ax = fig.add_axes([0.478, y, 0.464, 0.168])
            ax.grid(axis="y")
            ax.axhline(0, lw=0.7, c=MUTED)
            ax.axvspan(-11.66, 11.66, facecolor=TEAL, alpha=0.11, zorder=0)
            d = curves[(curves.sector == sec) & (curves.sign == 1) & (abs(curves.from_peak_min) < 101)]
            t = d.from_peak_min.to_numpy()
            for name, color, mark, w in [
                ("qlp_ppt", ORANGE, "s", 0.85),
                ("residual_ppt", INK, "o", 1.1),
            ]:
                a = d[name].to_numpy()
                baseline = 0.5 * (np.nanmedian(a[t < -42]) + np.nanmedian(a[t > 42]))
                ax.plot(t, (a - baseline) / 10, lw=w, ms=3.1, color=color, marker=mark)
            ax.set(
                xlim=(-102, 102),
                ylim=(-0.45, 0.98),
                yticks=[-0.3, 0, 0.3, 0.6, 0.9],
                ylabel="Extra light (%)",
            )
            if i == 2:
                ax.set_xlabel("Minutes from the centre of the selected window")
            else:
                ax.tick_params(labelbottom=False)
    caption(
        fig,
        "Left to right    •    A single sky-subtracted exposure, typical light lost in deep eclipses, and the seven-frame signal in the shaded interval. Red is positive and blue negative.\n"
        "Images show the same 13 × 13 pixels within each row. Each image is scaled separately. Shifting the comparison in time largely accounts for sector 100.\n"
        "We selected these events after inspecting the data. The two reductions share the same photons. The images alone cannot distinguish a flare, surface structure or a timing change.",
    )
    return fig


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out", type=Path, default=ROOT / "figures")
    save(figure(), p.parse_args().out / "excess.png")
