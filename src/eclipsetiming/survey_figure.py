"""Draw measured TESS flux, Gaia velocities and the published delay for two comparisons."""

import argparse
from pathlib import Path

import numpy as np
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.patches import Circle
from scipy.stats import binned_statistic, binned_statistic_2d

from .activity import TIC, cycle, variables
from .catalogue_orbit import LEAD, component
from .cohort_pixels import forecasts
from .core import DERIVED, RESULTS, ROOT, table
from .figures import INK, MUTED, ORANGE, PAPER, TEAL, caption, save, start
from .orbit import gaia_days


def image(ax, pixels, x, y, stretch):
    if pixels.shape != (13, 13):
        raise ValueError("Expected 13 x 13 stamp")
    d = np.arcsinh(pixels / (np.nanmax(pixels) * stretch))
    ax.imshow(
        d,
        origin="lower",
        cmap="magma",
        vmin=-0.19,
        vmax=np.arcsinh(1 / stretch),
        interpolation="nearest",
    )
    ax.add_patch(Circle((x, y), 2.5, facecolor="none", edgecolor="#7BF8EA", linewidth=1.15))
    ax.set_axis_off()


def known():
    tic = LEAD
    sec = 64
    fig = start(
        14,
        9.6,
        "How a star’s speed predicts a late eclipse",
        "TYC 8938-1456-1    /    TIC 302133881      •      Gaia measured two orbits in the spectra. TESS recorded the eclipses.",
    )
    o = forecasts().loc[tic]
    stamp = table("cohort-stamps", DERIVED)
    r = stamp[(stamp.tic == tic) & (stamp.sector == sec)].iloc[0]
    fig.text(0.065, 0.825, "Where the light disappears", weight="bold", fontsize=13)
    with np.load(DERIVED / "cohort-pixels.npz", allow_pickle=False) as z:
        prefix = f"t{tic}_s{sec}_"
        for j, (key, name) in enumerate(
            [("field", "One exposure"), ("deep", "Deep eclipse"), ("shallow", "Shallow eclipse")]
        ):
            x = 0.065 + 0.144 * j
            ax = fig.add_axes([x, 0.60, 0.133, 0.133 * 14 / 9.6])
            image(ax, z[prefix + key], r.x, r.y, 0.035 if j == 0 else 0.18)
            fig.text(x + 0.0665, 0.573, name, ha="center", fontsize=10.5, color=MUTED)
        t, f, _ = z[prefix + "series"].T
    phase = (cycle(o, t) + 0.21) % 1 - 0.21
    depth = 100 * (f / np.median(f) - 1)
    ax = fig.add_axes([0.564, 0.607, 0.38, 0.188])
    ax.set_title("One orbit of the pair takes 33 h 48 min", fontsize=13)
    ax.scatter(phase, depth, color="#86A6AB", s=2, alpha=0.35, edgecolors="none")
    b, edge, _ = binned_statistic(phase, depth, statistic="median", bins=260, range=(-0.21, 0.79))
    ax.plot((edge[:-1] + edge[1:]) / 2, b, color=INK, lw=1.8)
    ax.set(
        xlim=(-0.21, 0.79),
        xticks=[0, 0.25, 0.5, 0.75],
        ylim=(-10.8, 2),
        ylabel="Change in light (%)",
        xlabel="Fraction of the short orbit",
    )
    ax.grid(axis="y")
    ax.annotate(
        "Shallow",
        (0.5, -1.3),
        xytext=(0.5, -6.5),
        ha="center",
        color=MUTED,
        arrowprops=dict(arrowstyle="-", color=MUTED),
    )
    ax.annotate(
        "Deep",
        (0.029, -7.9),
        xytext=(0.15, -8.3),
        ha="left",
        color=MUTED,
        arrowprops=dict(arrowstyle="-", color=MUTED),
    )
    sb = table("spectroscopic-orbit", DERIVED).iloc[0]
    vel = table("published-velocities", RESULTS)
    d = table("published-sectors", RESULTS)
    start_day = sb.t_periastron2
    grid = np.linspace(0, sb.period2, 501)
    lag, rv = component(sb, grid + start_day)
    left = fig.add_axes([0.079, 0.194, 0.396, 0.237])
    right = fig.add_axes([0.564, 0.194, 0.38, 0.237])
    left.set_title("Speed along our line of sight", fontsize=13)
    right.set_title("Light travel time from the same orbit", fontsize=13)
    for axis in [left, right]:
        axis.set(
            xlim=(-7, 307),
            xticks=np.arange(0, 301, 60),
            xlabel="Days since closest approach of the pair and its companion",
        )
        axis.axhline(0, color="#BCC7CA", lw=0.8)
        axis.grid(axis="y")
    left.plot(grid, rv, color=TEAL, lw=2.35, label="Published outer orbit")
    left.scatter(
        (gaia_days(vel.btjd) - start_day) % sb.period2,
        vel.radial_velocity - vel.inner - sb.center_of_mass_velocity,
        color=INK,
        s=35,
        edgecolor=PAPER,
        lw=0.9,
        zorder=4,
        label="Gaia spectra",
    )
    left.set(ylabel="Receding speed (km/s)", ylim=(-20, 20))
    left.legend(loc="upper left", frameon=False, fontsize=9.5, ncol=2, handletextpad=0.5)
    right.plot(grid, lag, color=TEAL, lw=2.35, label="Predicted")
    for k, c, m in [("deep", INK, "o"), ("shallow", ORANGE, "^")]:
        a = d[d.kind == k]
        days = gaia_days(o.epoch_btjd + a.cycle * o.inner_days)
        right.scatter(
            (days - start_day) % sb.period2,
            a.observed_s,
            s=51,
            facecolors=c,
            marker=m,
            edgecolors=PAPER,
            lw=0.9,
            label=k.capitalize(),
            zorder=4 if k == "deep" else 3,
        )
    right.set(ylim=(-295, 238), ylabel="Eclipse delay (seconds)")
    right.legend(
        loc="upper center", ncol=3, frameon=False, fontsize=9.5, columnspacing=1.5, handletextpad=0.4
    )
    caption(
        fig,
        "Top   •   TESS sector 64. The two loss maps have separate brightness scales. Circles show the aperture. The curve combines all orbits in that sector.\n"
        "Below   •   Subtract the short orbit and mean velocity at left. At right, remove a fitted linear clock for each eclipse type. Each point represents one sector.\n"
        "With the 299-day orbit fixed by Gaia, the error for deep eclipses falls from 189 to 35 seconds when each of five seasons is withheld in turn.",
    )
    return fig


def phase_map(o, series, first, last):
    """Fixed time and phase bins with missing cells left blank. Never bridge a gap."""
    chosen = [(t, f) for sec, t, f, _ in series if first <= sec <= last]
    t = np.concatenate([t for t, f in chosen])
    rel = np.concatenate([100 * (f / np.median(f) - 1) for t, f in chosen])
    phi = (cycle(o, t) + 0.25) % 1 - 0.25
    # A single 30-minute cadence gives just over 40 exposures per orbit.
    # Keep identical bins across observing cadences.
    edges = np.arange(0, 381, 4.0)
    phases = np.linspace(-0.25, 0.75, 41)
    grid, _, _, _ = binned_statistic_2d(t - min(t), phi, rel, statistic="median", bins=[edges, phases])
    if np.ptp(t) > edges[-1]:
        raise ValueError("Map duration overflow")
    return grid, edges, phases


def active():
    fig = start(
        14,
        10.1,
        "A moving pattern behind the eclipses",
        "HD 268852    /    TIC 30407196      •      Line up the TESS measurements by the 20 h 25 min orbit. Time runs down each panel.",
    )
    o = forecasts("extra").loc[TIC]
    series = list(variables(o))
    cmap = LinearSegmentedColormap.from_list(
        "light", ["#112E51", "#246F8D", "#86BBC5", "#FBF7EA", "#E9AA58", "#BD5421", "#822720"]
    )
    cmap.set_bad("#D9DEE0")
    sections = [
        (1, 13, "2018 – 19"),
        (27, 39, "2020 – 21"),
        (61, 69, "2023"),
        (87, 98, "Dec 2024 – Jan 2026"),
    ]
    for j, (s1, s2, title) in enumerate(sections):
        ax = fig.add_axes([0.079 + 0.217 * j, 0.49, 0.20, 0.303])
        a, t, p = phase_map(o, series, s1, s2)
        colors = ax.pcolormesh(p, t, a, cmap=cmap, vmin=-5, vmax=5, shading="flat", rasterized=True)
        ax.set_title(title, fontsize=12.4)
        ax.set(
            ylim=(max(t), 0),
            xticks=[0, 0.25, 0.5],
            yticks=[0, 90, 180, 270, 360],
            xlabel="Orbital phase",
        )
        if j == 0:
            ax.set_ylabel("Days from first exposure")
        else:
            ax.tick_params(labelleft=False)
    cbax = fig.add_axes([0.724, 0.843, 0.187, 0.012])
    cb = fig.colorbar(colors, cax=cbax, orientation="horizontal", ticks=[-5, 0, 5])
    cb.ax.set_xticklabels(["−5%", "0", "+5%"], fontsize=9)
    fig.text(
        0.07,
        0.836,
        "The deep eclipse stays at phase zero. The broad stripes move.",
        fontsize=12.5,
        weight="bold",
    )
    ax = fig.add_axes([0.079, 0.158, 0.502, 0.20])
    stats = table("activity-periods", RESULTS)
    d = stats[stats.mask_sigma == 4]
    x = np.arange(len(d))
    diff = 1440 * (d.period_days - o.inner_days)
    ax.axhline(0, color=INK, lw=1.1)
    ax.vlines(x, 0, diff, color="#90B9BD", lw=1.8)
    ax.scatter(x, diff, s=26, color=TEAL, zorder=3)
    marks = [0, 6, 12, 18, 24, 30, 36, 40]
    ax.set(
        xlim=(-1, len(d)),
        xticks=marks,
        xticklabels=d.sector.to_numpy()[marks],
        xlabel="TESS sector in observing order",
        ylabel="Minutes longer than orbit",
    )
    ax.grid(axis="y")
    ax.set_title(f"The wave takes longer by a median of {np.median(diff):.1f} minutes", fontsize=12.3)
    ax = fig.add_axes([0.666, 0.158, 0.26, 0.20])
    ax.set_title("Two telescopes, the same dates", fontsize=12.3)
    pairs = table("survey-pairs", RESULTS)
    d = pairs[pairs.tic == TIC]
    for q, col, marker, name in [(True, TEAL, "o", "Outside"), (False, ORANGE, "^", "Near eclipse")]:
        a = d[d.outside == q]
        ax.scatter(
            a.tess_pct, a.g_pct, s=48, c=col, marker=marker, edgecolor=PAPER, label=name, zorder=4
        )
    ax.legend(frameon=False, loc="upper left", fontsize=9.2, handletextpad=0.25)
    ax.grid()
    ax.set(xlabel="TESS light change (%)", ylabel="Gaia light change (%)")
    caption(
        fig,
        "Each cell is the median of measured flux in 4 days and 1/40 of a cycle, relative to the sector median. Grey means no samples.\n"
        "Fitting the wave excludes both eclipses. Nine observing dates contribute the 13 pairs at right. Starspots could produce this pattern.",
    )
    return fig


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out", type=Path, default=ROOT / "figures")
    p.add_argument("--only", choices=["published", "activity"])
    args = p.parse_args()
    for key, draw in (("published", known), ("activity", active)):
        if args.only is None or args.only == key:
            save(draw(), args.out / f"{key}.png")
