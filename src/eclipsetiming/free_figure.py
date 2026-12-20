"""Draw timing data, rival solutions and the subsequent comparison with astrometry."""

import argparse
import json
from pathlib import Path

import numpy as np
from astropy.time import Time
from matplotlib import pyplot as plt
from matplotlib.ticker import FixedLocator, FuncFormatter, NullLocator

from .core import BJD0, DAY, DERIVED, PRIMARY, RESULTS, ROOT, table, targets
from .figures import GRID, INK, MUTED, ORANGE, PAPER, TEAL, save, years
from .free_compare import candidates, components
from .free_medians import fit_period, sector_medians
from .free_period import PIVOT, sample, wave
from .orbit import orbit

PLUM = "#80548F"


def page(title, description, height=10.5):
    fig = plt.figure(figsize=(13.2, height))
    fig.text(0.065, 0.956, title, fontsize=22, weight="bold", va="top")
    fig.text(0.066, 0.903, description, fontsize=12, color=MUTED, va="top")
    return fig


def timing(folder):
    tic = PRIMARY[0]
    star = targets().loc[tic]
    d = sample(table("events", DERIVED), tic)
    fits = dict(candidates(folder, tic))
    best, other = fits["ellipse"], fits["ellipse-other"]
    times = d.t.to_numpy()
    t = np.linspace(min(times), max(times), 2501)
    trend, delay = components(best, t)
    alternative = sum(components(other, t)) - trend
    checks = table("free-period-comparison", folder)
    match = checks[(checks.tic == tic) & (checks.kind == "ellipse") & (checks.grid == "uniform")].iloc[0]
    gaia = match.zero_s + match.scale * orbit(star, t + PIVOT)[0]
    x = years(t + PIVOT)
    observed = years(times + PIVOT)
    y = (d.y.to_numpy() - components(best, times)[0]) / 60
    fig = page(
        "How long is the wider orbit?",
        f"TIC {tic}    /    The deep eclipse repeats every 31½ hours. Its arrival time shifts by several minutes.",
    )
    for i, top in enumerate((0.798, 0.424)):
        ax = fig.add_axes([0.116, top - 0.255, 0.827, 0.239])
        ax.set_ylim(-10, 10)
        ax.set_xlim(2018.88, 2026.40)
        for idx in d.groupby("sector").indices.values():
            ax.axvspan(observed[idx].min(), observed[idx].max(), color=GRID, alpha=0.48, lw=0)
        ax.set_yticks([-8, -4, 0, 4, 8], ["8 late", "4 late", "On time", "4 early", "8 early"][::-1])
        ax.set_ylabel("Minutes", labelpad=11, color=MUTED)
        ax.grid(axis="y", lw=0.7)
        ax.axhline(0, color=MUTED, lw=0.85, alpha=0.67)
        ax.set_xticks(np.arange(2019, 2027))
        ax.tick_params(labelsize=10.1, pad=6)
        ax.spines["bottom"].set_visible(False)
        ax.spines["left"].set_visible(False)
        if i == 0:
            title = "Fit the TESS eclipses alone"
            alt = ax.plot(
                x,
                alternative / 60,
                color=PLUM,
                lw=2,
                ls=(0, (4, 2.5)),
                label=f"Alternative  ·  {other.period_d:.0f} days",
            )[0]
        else:
            title = "Compare with motion on the sky"
            alt = ax.plot(x, gaia / 60, color=ORANGE, lw=4.0, label=f"Gaia  ·  {star.period:.0f} days")[
                0
            ]
        obs = ax.scatter(
            observed,
            y,
            s=18,
            color=INK,
            edgecolors=PAPER,
            linewidths=0.35,
            zorder=4,
            label="TESS measurement",
        )
        main = ax.plot(
            x,
            delay / 60,
            color=TEAL,
            lw=2.35,
            ls="-" if not i else (0, (4, 2)),
            label=f"TESS ellipse  ·  {best.period_d:.0f} days",
        )[0]
        fig.text(0.066, top + 0.021, title, weight="bold", fontsize=14, va="center")
        ax.legend(
            handles=[obs, main, alt],
            bbox_to_anchor=(1.01, 1.157),
            loc="center right",
            ncol=3,
            handletextpad=0.5,
            columnspacing=1.45,
            fontsize=10,
            frameon=False,
            markerscale=1.5,
        )
    fig.text(
        0.066,
        0.098,
        f"Each dot is one of {len(d)} eclipses. Shaded strips mark the eight observing runs. Lines in the gaps are predictions.",
        fontsize=11.1,
        weight="bold",
    )
    fig.text(
        0.066,
        0.058,
        "Both panels use the same reference period for the close pair. We adjusted the vertical scale and zero point of Gaia’s\ncurve to compare it with the timing fit. Gaia’s orbital period and phase stayed fixed.",
        fontsize=10.4,
        linespacing=1.4,
        color=MUTED,
        va="center",
    )
    return fig


def scans(folder):
    data = table("free-period-scan", folder)
    peaks = table("free-period-peaks", folder)
    fig = page(
        "Which periods fit the eclipse times?",
        "We fitted a sine wave at each trial period and let the short orbital period vary. Lower timing error is better.",
        9.6,
    )
    for i, tic in enumerate(PRIMARY):
        top = 0.797 - 0.362 * i
        g = peaks[peaks.tic == tic]
        best, other = g[g["sample"] == "deep"].iloc[:2].itertuples()
        shallow = g[g["sample"] == "shallow"].iloc[0]
        omitted = g[(g["sample"].str.startswith("omit-")) & (g["rank"] == 1)]
        q = data[(data.tic == tic) & (data["sample"] == "deep")]
        ax = fig.add_axes([0.092, top - 0.236, 0.592, 0.222])
        ax.set_xscale("log")
        ax.set_xlim(100, 3000)
        ticks = [100, 150, 200, 300, 500, 750, 1000, 1500, 2000, 3000]
        ax.xaxis.set_major_locator(FixedLocator(ticks))
        ax.xaxis.set_major_formatter(FuncFormatter(lambda x, pos: f"{x:.0f}"))
        ax.xaxis.set_minor_locator(NullLocator())
        maxy = 265 if i == 0 else 192
        ax.set_ylim(0, maxy)
        ax.set_yticks(np.arange(0, maxy, 50))
        ax.set_ylabel("Timing error (seconds)", color=MUTED)
        ax.grid(axis="y")
        ax.plot(q.period_d, q.rms_s, color=MUTED, lw=1.45)
        ax.axhline(best.linear_s, color=MUTED, alpha=0.65, linestyle=(0, (2, 3)), lw=1)
        ax.tick_params(labelsize=9.5, pad=5)
        for r, c, dx in ((best, TEAL, 12), (other, PLUM, -12)):
            ax.plot(r.period_d, r.rms_s, "o", color=c, ms=8, mec=PAPER, zorder=4)
            ax.annotate(
                f"{r.period_d:.0f} days",
                xy=(r.period_d, r.rms_s),
                xytext=(dx, -13),
                textcoords="offset points",
                ha="left" if dx > 0 else "right",
                weight="bold",
                color=c,
                fontsize=11,
            )
        fig.text(0.066, top + 0.025, f"TIC {tic}", fontsize=15, weight="bold")
        fig.text(
            0.248,
            top + 0.025,
            f"{best.n} deep eclipses   /   {best.sectors} runs   /   {len(omitted)} seasons",
            fontsize=11,
            color=MUTED,
        )
        for j, (label, value) in enumerate(
            [
                ("Deep eclipses", f"{best.period_d:.0f} days"),
                ("Shallow eclipses", f"{shallow.period_d:.0f} days"),
                ("Omit one season", f"{omitted.period_d.min():.0f}–{omitted.period_d.max():.0f}"),
                ("Gaia orbit", f"{targets().loc[tic].period:.0f} days"),
            ]
        ):
            y = top - 0.050 - j * 0.049
            fig.text(0.715, y, label, fontsize=10.8, color=MUTED)
            fig.text(
                0.944, y, value, fontsize=11.3, ha="right", weight="bold", color=TEAL if j == 0 else INK
            )
    fig.text(
        0.39, 0.142, "Trial period in days  ·  logarithmic scale", color=MUTED, ha="center", fontsize=10
    )
    fig.text(
        0.066,
        0.084,
        "The dashed line is the error for a fixed period. The two lowest valleys mark the best fit and its strongest rival.",
        weight="bold",
        fontsize=10.7,
    )
    fig.text(
        0.066,
        0.048,
        "Each search used TESS alone. The Gaia periods are shown for comparison. The season ranges show sensitivity to missing data.",
        fontsize=10.3,
        color=MUTED,
    )
    return fig


def medians(folder):
    tic = PRIMARY[0]
    results = table("free-period-medians", folder)
    fit = results[(results.tic == tic) & (results.omit == 0)].iloc[0]
    deep = sample(table("events", DERIVED), tic)
    d = deep[deep.season != fit.omit]
    med = sector_medians(d)
    event_beta, _ = fit_period(d, fit.event_period_d)
    median_beta, _ = fit_period(med, fit.median_period_d)
    centers = med.set_index("sector")
    fig = page(
        "One point per run hides the timing drift",
        f"TIC {tic}    /    We left out 2019 and fitted a sine wave two ways using the same six TESS runs.",
        9.2,
    )
    for i, (sector, g) in enumerate(d.groupby("sector")):
        ax = fig.add_axes([0.102 + (i % 3) * 0.298, 0.547 - (i // 3) * 0.34, 0.255, 0.225])
        ax.set_title(f"Sector {sector}    /    {len(g)} eclipses", fontsize=12, pad=8)
        ax.set(xlim=(-15.5, 15.5), ylim=(-260, 260), xticks=[-10, 0, 10], yticks=range(-240, 241, 120))
        ax.grid(axis="y")
        ax.axhline(0, color=MUTED, lw=0.9)
        mid, zero = centers.loc[sector, ["t", "y"]]
        t = np.linspace(g.t.min(), g.t.max(), 151)
        for period, beta, color, style, label in (
            (fit.event_period_d, event_beta, TEAL, "-", "Individual fit"),
            (fit.median_period_d, median_beta, ORANGE, "--", "Median fit"),
        ):
            ax.plot(
                t - mid,
                wave(t, 1 / period) @ beta - zero,
                color=color,
                ls=style,
                lw=2.2,
                label=f"{label} · {period:.1f} days",
            )
        ax.scatter(
            g.t - mid, g.y - zero, s=33, color=INK, edgecolor=PAPER, lw=0.9, zorder=3, label="Eclipse"
        )
        ax.scatter(
            0, 0, marker="D", s=95, facecolor="none", edgecolor=INK, lw=1.6, zorder=4, label="Run median"
        )
        if i == 0:
            fig.legend(
                *ax.get_legend_handles_labels(),
                loc="center",
                bbox_to_anchor=(0.51, 0.836),
                ncol=4,
                frameon=False,
                fontsize=11.5,
                handlelength=2.6,
            )
    fig.text(0.034, 0.49, "Seconds relative to each run’s median", rotation=90, ha="center", va="center")
    fig.text(0.52, 0.146, "Days from each run’s median date", ha="center", fontsize=11)
    fig.text(
        0.065,
        0.091,
        f"On the same {len(d)} eclipses, the {fit.median_period_d:.1f}-day curve misses by "
        f"{fit.median_on_events_s:.0f} seconds RMS. The {fit.event_period_d:.1f}-day curve misses by "
        f"{fit.event_rms_s:.0f} seconds RMS.",
        fontsize=11.5,
        weight="bold",
    )
    fig.text(
        0.065,
        0.05,
        "Each panel subtracts the same median from the measurements and both curves. Each run has equal weight.",
        fontsize=10.5,
        color=MUTED,
    )
    return fig


def spectra(folder):
    """A real line at three ranks of the score and the comparison for every transit."""
    tic = PRIMARY[0]
    scores = table("free-period-spectra", folder)
    data = (
        scores[(scores.tic == tic) & (scores.variant == "base")]
        .sort_values("btjd")
        .reset_index(drop=True)
    )
    profiles = table("free-period-lines", folder)
    profiles = profiles[(profiles.tic == tic) & (profiles.line == 2)]
    gain = 100 * (1 - data.ellipse / data["ellipse-other"])
    total = 100 * (1 - data.ellipse.sum() / data["ellipse-other"].sum())
    order = gain.sort_values().index
    ids = [order[-1], order[len(order) // 2], order[0]]
    fits = dict(candidates(folder, tic))
    winner, rival = (f"{fits[k].period_d:.0f}" for k in ("ellipse", "ellipse-other"))
    fig = page(
        "Which orbit predicts how the stars move?",
        f"TIC {tic}    /    If the eclipse delay grows as the pair moves away, we can predict its speed from the timing.",
        9.5,
    )
    fig.text(0.066, 0.822, "One calcium line at three dates", fontsize=14, weight="bold")
    ticks = [853.8, 854.1, 854.4, 854.7, 855.0]
    for j, (i, label) in enumerate(zip(ids, ["Largest gain", "Median gain", "Only loss"], strict=True)):
        row = data.loc[i]
        d = profiles[profiles.transit_id == row.transit_id].sort_values("nm")
        date = Time(row.btjd + BJD0, format="jd", scale="tdb").strftime("%d %b %Y")
        ax = fig.add_axes([0.093 + 0.3 * j, 0.505, 0.25, 0.235])
        ax.set_title(f"#{i + 1}   /   {date}   /   {label}", loc="left", fontsize=10.6, pad=10)
        ax.set(xlim=(853.55, 855.33), xticks=ticks, ylim=(0.43, 1.22), yticks=[0.5, 0.7, 0.9, 1.1])
        ax.tick_params(labelsize=9, pad=5)
        ax.grid(axis="y")
        if j == 0:
            ax.set_ylabel("Relative brightness")
        else:
            ax.tick_params(labelleft=False)
        if j == 1:
            ax.set_xlabel("Wavelength (nm)")
        (primary,) = ax.plot(d.nm, d.ellipse, color=TEAL, lw=2.4, label=winner + " days")
        (alt,) = ax.plot(
            d.nm, d["ellipse-other"], color=PLUM, lw=2.3, ls=(0, (3, 1.8)), label=rival + " days"
        )
        measured = ax.scatter(
            d.nm, d.flux, s=15, c=INK, linewidth=0.35, edgecolor=PAPER, zorder=4, label="Gaia spectrum"
        )
    fig.legend(
        handles=[measured, primary, alt],
        loc="center right",
        bbox_to_anchor=(0.957, 0.831),
        ncol=3,
        frameon=False,
        fontsize=10.6,
        markerscale=1.5,
        handletextpad=0.6,
    )
    fig.text(0.066, 0.366, f"All three lines in {len(data)} spectra", weight="bold", fontsize=14)
    fig.text(
        0.945,
        0.366,
        f"The {winner}-day orbit fit better in {(gain > 0).sum()} of {len(data)}",
        ha="right",
        weight="bold",
        fontsize=12,
        color=TEAL,
    )
    ax = fig.add_axes([0.093, 0.146, 0.85, 0.182])
    x = np.arange(1, len(data) + 1)
    ax.set(xlim=(0.4, len(data) + 0.6), ylim=(-6, 64), xticks=x, yticks=[0, 20, 40, 60])
    ax.yaxis.set_major_formatter(FuncFormatter(lambda n, pos: f"{n:.0f}%"))
    ax.tick_params(labelsize=9, pad=5)
    ax.set_ylabel("Error reduction", fontsize=10.2)
    ax.set_xlabel("Gaia spectra in date order   /   September 2015 to December 2019", fontsize=10.3)
    ax.grid(axis="y")
    ax.axhline(0, color=MUTED, lw=0.95)
    for group, rows in data.groupby("group"):
        if group % 2:
            ax.axvspan(
                rows.index.min() + 0.5, rows.index.max() + 1.5, color=GRID, lw=0, alpha=0.34, zorder=0
            )
    colors = np.where(gain > 0, TEAL, PLUM)
    ax.vlines(x, 0, gain, color=colors, lw=3.0)
    ax.scatter(x, gain, c=colors, s=32, zorder=4)
    for i in ids:
        ax.annotate(
            f"{gain[i]:+.1f}%",
            (i + 1, gain[i]),
            xytext=(0, 6 if i == ids[0] else 9),
            textcoords="offset points",
            ha="center",
            weight="bold",
            fontsize=9.8,
            color=colors[i],
        )
    fig.text(
        0.066,
        0.031,
        f"Each prediction used line shapes fitted outside its time interval. Shading separates six intervals. The {winner}-day model reduced\n"
        f"total weighted squared error by {total:.1f}% relative to {rival} days. Each line allows a local slope and offset. The tests share training data.",
        color=MUTED,
        fontsize=10.3,
        linespacing=1.43,
        va="bottom",
    )
    return fig


def tracks(folder, tic):
    """One model sample per expected eclipse. Only the points dictionary contains observations."""
    events = table("events", DERIVED)
    actual = events[(events.tic == tic) & (events.cycle % 1 == 0)].sort_values("cycle")
    first = int(actual.cycle.min())
    n = np.arange(first, actual.cycle.max() + 1)
    period, epoch = np.polyfit(actual.cycle, actual.btjd - actual.offset_s / DAY, 1)
    t = epoch + n * period - PIVOT
    ix = actual.cycle.to_numpy().astype(int) - first
    shape = dict(candidates(folder, tic))
    ref = components(shape["ellipse"], t)[0]
    star = targets().loc[tic]
    path = orbit(star, t + PIVOT)[0]
    comparison = table("free-period-comparison", folder)
    data = dict(
        tic=tic,
        first=first,
        days=period,
        gaia=star.period,
        dates=Time(t + PIVOT + BJD0, format="jd", scale="tdb").iso.tolist(),
        points={
            int(i): [int(s), round(float(y - ref[i]), 2)]
            for i, s, y in zip(ix, actual.sector, actual.offset_s, strict=True)
        },
    )
    for kind in ("sine", "ellipse"):
        best, other = shape[kind], shape[kind + "-other"]
        line, signal = components(best, t)
        match = comparison[
            (comparison.tic == tic) & (comparison.kind == kind) & (comparison.grid == "uniform")
        ].iloc[0]
        data[kind] = dict(
            period=best.period_d,
            rival=other.period_d,
            error=best.rms_s,
            otherError=other.rms_s,
            main=np.round(line + signal - ref, 2).tolist(),
            other=np.round(sum(components(other, t)) - ref, 2).tolist(),
            sky=np.round(line + match.zero_s + match.scale * path - ref, 2).tolist(),
        )
    return data


def viewer(source, path):
    content = json.dumps(
        [tracks(source, tic) for tic in PRIMARY], separators=(",", ":"), allow_nan=False
    )
    template = Path(__file__).with_name("free_viewer.html").read_text()
    code = Path(__file__).with_name("free_viewer.js").read_text()
    payload = template.replace("__TRACKS__", content).replace("__CODE__", code)
    if path.exists() and path.read_text() == payload:
        return
    with path.open("x") as f:
        f.write(payload)


def run(source, out):
    save(timing(source), out / "free-period-orbit.png")
    save(scans(source), out / "free-period-scan.png")
    save(medians(source), out / "free-period-medians.png")
    save(spectra(source), out / "free-period-spectra.png")
    viewer(source, out / "free-period.html")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source", type=Path, default=RESULTS)
    parser.add_argument("--out", type=Path, default=ROOT / "figures")
    args = parser.parse_args()
    run(args.source, args.out)
