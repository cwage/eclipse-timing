"""Show the observed H-alpha absorption and the differences between nights."""

import argparse
from pathlib import Path

from .core import RESULTS, ROOT, table
from .figures import GRID, INK, MUTED, ORANGE, TEAL, caption, save, start
from .hi_halpha import V, adjusted, basis, inputs, nights, profiles, remove

LABELS = ["24 Nov 2023", "30 Nov 2023", "24 Apr 2024"]


def difference(y):
    return 1.5 * remove(y - y.mean(axis=0), basis()) * 100


def show():
    obs, data, refs = inputs()
    raw = profiles(obs, data)[0]
    field = profiles(obs, adjusted(obs, data, refs))[0]
    avg = nights(obs) @ raw
    delta = difference(avg)
    corrected = difference(nights(obs) @ field)
    loc = table("hi-halpha-locations", RESULTS)
    entries = loc[(loc.method == "main") & (loc.data == "native") & (loc.lmjm == 0)]
    fig = start(
        13.7,
        8.65,
        "A small change inside the hydrogen line",
        "TIC 350100733    /    The bright star is held at zero. Orange dashes show where a faint companion’s line might fall.",
    )
    fig.text(0.089, 0.814, "H-alpha absorption", weight="bold", fontsize=13)
    fig.text(0.558, 0.814, "Change from the other two nights", weight="bold", fontsize=13)
    fig.text(
        0.089,
        0.776,
        "Grey traces are 20-minute exposures. Black is the mean.",
        color=MUTED,
        fontsize=10.3,
    )
    fig.text(
        0.558,
        0.776,
        "Green uses the spectra as supplied. Dots include a field correction.",
        color=MUTED,
        fontsize=10.3,
    )
    for j, (members, row) in enumerate(zip(nights(obs), entries.itertuples(), strict=True)):
        y = 0.593 - 0.201 * j
        left = fig.add_axes([0.09, y, 0.398, 0.145])
        right = fig.add_axes([0.56, y, 0.387, 0.145])
        left.text(
            0.0, 1.07, LABELS[j], weight="bold", color=INK, fontsize=10.3, transform=left.transAxes
        )
        right.text(
            0.0,
            1.07,
            f"Expected   {row.expected:+.0f} km/s".replace("-", "−"),
            color=ORANGE,
            fontsize=10.3,
            weight="bold",
            transform=right.transAxes,
        )
        right.text(
            1,
            1.07,
            f"Fitted   {row.lag:+.0f} km/s".replace("-", "−"),
            color=TEAL,
            fontsize=10.3,
            weight="bold",
            ha="right",
            transform=right.transAxes,
        )
        for ax in [left, right]:
            ax.set(xlim=(-370, 370), xticks=[-300, -200, -100, 0, 100, 200, 300])
            ax.grid(axis="y")
            ax.axvline(0, color=GRID, lw=1)
            ax.axvline(row.expected, color=ORANGE, lw=1.55, ls="--", zorder=4)
            if j < 2:
                ax.tick_params(labelbottom=False)
            else:
                ax.set_xlabel("Velocity relative to the bright star  (km/s)")
        left.plot(V, raw[members > 0].T, color="#A6B7C0", lw=1.05)
        left.plot(V, avg[j], color=INK, lw=1.75)
        left.set(ylim=(0.68, 1.01), yticks=[0.7, 0.8, 0.9, 1.0])
        right.set(ylim=(-3.55, 4.5), yticks=[-3, 0, 3], yticklabels=["−3%", "0", "+3%"])
        right.axhline(0, color=MUTED, lw=0.8)
        right.plot(V, delta[j], color=TEAL, lw=1.8)
        right.plot(V[::3], corrected[j, ::3], ".", color=INK, ms=3.2)
        right.plot(row.lag, 4.0, marker="v", ms=7, color=TEAL, clip_on=False)
    fig.text(0.029, 0.47, "Relative intensity", color=MUTED, rotation=90, va="center")
    caption(
        fig,
        "We allow the broad line depth and the baseline to change. The triangles locate each best-fitting excess. The companion interpretation is tentative.\nOne Nov 30 exposure favours a different peak. The 2017 low-resolution spectrum is inconclusive.  •  LAMOST DR12 v2.0   /   Gaia   /   TESS",
    )
    return fig


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out", type=Path, default=ROOT / "figures")
    save(show(), p.parse_args().out / "hi-halpha.png")
