"""Illustrate the low resolving power of one night for the two physical hypotheses."""

import argparse
from pathlib import Path

import numpy as np

from .core import RESULTS, ROOT, C, table
from .figures import INK, MUTED, ORANGE, PAPER, TEAL, caption, save, start
from .hi_halpha import HA
from .hi_north_data import load, locked_predictions
from .hi_north_fit import fixed
from .hi_north_hydrogen import earth, get_line
from .hi_north_test import expected, original


def observations():
    t = table("hi-north-times", ROOT / "data/derived")
    k = t[t.signal].lmjm.item()
    raw = load()[f"R3_{k}"]
    spec = get_line(raw, k, earth()[k])
    v = C * np.log(spec.wave / HA)
    index = np.searchsorted(raw[0], spec.wave)
    flux = raw[1, index]
    flux /= np.median(flux)
    forecast = original(locked_predictions())
    models = {}
    for name, g in forecast[forecast.arm == "R"].groupby("model"):
        y, x, _ = expected([spec], g)
        factor = fixed(y, x)["factor"]
        models[name] = flux + (y - factor * x) / spec.weight
    return v, flux, spec.weight, models


def figure():
    v, flux, weight, models = observations()
    fig = start(
        13.8,
        7.35,
        "What can one spectrum tell us?",
        "TIC 289095474    /    LAMOST, 1 January 2020. Two predictions for the same hydrogen absorption line.",
    )
    ax = fig.add_axes([0.079, 0.29, 0.464, 0.467])
    ax.set_title("Twenty minutes of starlight", loc="left", weight="bold")
    ax.scatter(v, flux, color=MUTED, s=10, alpha=0.38, lw=0)
    x = []
    obs = []
    err = []
    for z in np.arange(-640, 641, 40):
        use = (v >= z - 20) & (v < z + 20)
        w = weight[use] ** 2
        x.append(w @ v[use] / w.sum())
        err.append(1 / np.sqrt(w.sum()))
        obs.append(w @ flux[use] / w.sum())
    ax.errorbar(x, obs, yerr=err, color=INK, mec=PAPER, mew=0.6, ecolor=MUTED, lw=0.85, fmt="o", ms=5.5)
    ax.plot(v, models["one"], color=ORANGE, lw=3.2, label="One moving spectrum")
    ax.plot(v, models["outer"], color=TEAL, lw=2, ls=(0, (4, 3)), label="Two moving spectra")
    ax.set(
        xlim=(-655, 655),
        ylim=(0.36, 1.36),
        xlabel="Velocity relative to H-alpha at rest (km/s)",
        ylabel="Flux relative to the median in this window",
    )
    ax.grid(axis="y")
    ax.legend(loc="lower left", fontsize=9.2, frameon=False)
    ax = fig.add_axes([0.662, 0.29, 0.29, 0.467])
    ax.set_title("The other absorption lines", loc="left", weight="bold")
    t = table("hi-north-test", RESULTS)
    d = t[
        (t["sample"] == "best")
        & (t.variant == "mask6")
        & (t["mask"] == "all")
        & t.motion
        & (t.metal == 0)
    ]
    r = d.groupby(["first", "second"]).delta_gain.sum().reset_index()
    for j, row in enumerate(r.itertuples()):
        a = row.delta_gain
        col = TEAL if a > 0 else ORANGE
        ax.plot([0, a], [j, j], lw=2.3, color=col)
        ax.scatter(a, j, s=46, color=col, zorder=3)
        ax.text(
            a + 0.45 * np.sign(a),
            j,
            f"{a:+.1f}",
            va="center",
            ha="left" if a > 0 else "right",
            weight="bold",
            color=col,
        )
    ax.axvline(0, lw=1, color=MUTED)
    ax.set(
        yticks=np.arange(len(r)),
        yticklabels=[f"{s.first} / {s.second}" for s in r.itertuples()],
        xlim=(-9.2, 9.4),
        ylim=(len(r) - 0.25, -1.3),
        xticks=[-8, -4, 0, 4, 8],
        xlabel="Change in weighted error",
    )
    ax.text(-4.6, -0.84, "One fits better", color=ORANGE, ha="center", fontsize=9.3, weight="bold")
    ax.text(4.7, -0.84, "Two fit better", color=TEAL, ha="center", fontsize=9.3, weight="bold")
    ax.grid(axis="x", alpha=0.65)
    ax.tick_params(axis="y", labelsize=9.2)
    fig.text(0.078, 0.158, "Both predictions fall within the scatter.", weight="bold", fontsize=11.4)
    fig.text(0.597, 0.158, "The preferred model depends on temperature.", weight="bold", fontsize=11.4)
    caption(
        fig,
        "Left, individual samples and 40 km/s averages. Both fits allow a local brightness trend and line strength. The velocities were fixed from Gaia spectra.\nRight, assumed temperatures (K) in the pair. The single star uses the hotter value. Scores use both bands after masking spikes. Positive favours two profiles.\nLAMOST DR12 v2.0   /   observation 783810003, last exposure     •     ESA / Gaia / DPAC     •     PHOENIX",
    )
    return fig


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out", type=Path, default=ROOT / "figures")
    save(figure(), p.parse_args().out / "hi-north.png")
