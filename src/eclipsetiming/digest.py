"""The complete reading copy. Keep the two earlier editions intact."""

import argparse
from pathlib import Path

from . import atlas, excess_figure, interval_figure
from .book import page, paragraph, rule
from .core import PRIMARY, RESULTS, ROOT, table
from .figures import INK, MUTED, TEAL
from .roberts import TIC
from .velocity_clock import stars


def lead():
    fig = page(
        "When the eclipses arrive",
        "TESS    /    GAIA                                      MORNING NOTES",
    )
    paragraph(
        fig,
        0.771,
        "The clearest test is on the next page.",
        "We measured hundreds of eclipses of a known pair. A problem with the exposure times distorted four visits.\n"
        "Once we applied the spacecraft correction, both sets of eclipses followed the curve predicted by the stars’ motion.",
        TEAL,
    )
    rule(fig, 0.619)
    cols = [0.061, 0.241, 0.428, 0.601, 0.771]
    for x, label in zip(
        cols,
        ["TIC", "Inner orbit", "Constant period", "Orbit from Gaia¹", "Velocity scale²"],
        strict=True,
    ):
        fig.text(x, 0.576, label, size=11.3, weight="bold", color=MUTED)
    data = table("velocity-timing", RESULTS)
    d = data[data.kind == "deep"].set_index("tic")
    objects = stars()
    for j, tic in enumerate((TIC, *PRIMARY)):
        row = d.loc[tic]
        line = [
            str(tic),
            f"{objects.loc[tic, 'inner_days'] * 24:.2f} hours",
            f"{row.linear_rms_s:.1f} s",
            f"{row.fit_rms_s:.1f} s",
            f"{row.gaia_rms_s:.1f} s",
        ]
        for k, (x, value) in enumerate(zip(cols, line, strict=True)):
            fig.text(
                x,
                0.524 - j * 0.050,
                value,
                size=13.3,
                color=TEAL if k >= 3 and row.linear_rms_s > float(value.split()[0]) else INK,
                weight="bold" if k != 1 else "normal",
            )
    rule(fig, 0.397)
    fig.text(
        0.061,
        0.356,
        "Errors for deep eclipse times in TESS pixels, one median per visit. Each test left out a whole observing season.",
        size=11.5,
    )
    fig.text(
        0.061,
        0.316,
        "¹ Fit the size and direction of the delay to the other seasons.     ² Set both from the velocities measured by Gaia.",
        size=11,
        color=MUTED,
    )
    paragraph(
        fig,
        0.256,
        "The third row is a warning.",
        "The eclipse times follow the long orbit, but the combined spectrum moves the opposite way. Several stars\n"
        "can contribute light. These stars and their short periods have a catalogue history. Priority remains open.",
    )
    rule(fig, 0.121)
    fig.text(
        0.061,
        0.068,
        "02–05    Clock and speed tests        /        06–10    Main fields        /        11–14    Comparison stars        /        15–16    Older data        /        17    Predictions",
        fontsize=10.35,
        color=MUTED,
    )
    return fig


def replay_note():
    fig = page("What changed when we corrected four clocks?", "RECHECK    /    TIC 364112579")
    results = table("roberts-replay", RESULTS).set_index("mode")
    fig.text(
        0.061,
        0.758,
        "We reproduced all 11 published sector offsets from 77,270 public brightness measurements.",
        size=14.1,
        weight="bold",
        color=TEAL,
    )
    fig.text(
        0.061,
        0.709,
        "The previous page times each dip separately. Here we repeat Andrew Roberts’s 2026 test with one shift per sector.",
        size=11.8,
    )
    cols = [0.061, 0.403, 0.604, 0.797]
    for x, label in zip(
        cols, ["Clock used", "Delay coefficient", "Scaled Δχ²", "Selected"], strict=True
    ):
        fig.text(x, 0.628, label, size=11.5, color=MUTED, weight="bold")
    rule(fig, 0.606)
    for j, (key, text) in enumerate(
        [
            ("native", "Original product times"),
            ("late_only", "Replace S100–103 times"),
            ("drop_late", "Omit the four visits"),
        ]
    ):
        d = results.loc[key]
        for x, val in zip(
            cols,
            [
                text,
                f"{d.fixed_A_s:.1f} ± {d.fixed_A_error_rescaled_s:.1f} s",
                f"{d.scaled_delta_chi2:.2f}",
                "Yes" if d.selected else "No",
            ],
            strict=True,
        ):
            fig.text(
                x,
                0.549 - j * 0.055,
                val,
                size=13,
                weight="bold" if j == 1 else "normal",
                color=TEAL if j == 1 else INK,
            )
    rule(fig, 0.403)
    fig.text(
        0.061,
        0.36,
        "Gaia’s reference is 64.1 light seconds. The catalogue requires a scaled improvement above 25, among other cuts.",
        size=11.7,
    )
    fig.text(
        0.061,
        0.322,
        "The correction helps. It still leaves sizeable scatter. The uncertainties use the original method’s rescaling.",
        size=11.7,
    )
    paragraph(
        fig,
        0.255,
        "Why the individual timings are useful",
        "A whole light curve can change shape. Measuring each dip locally lets us test the two eclipses separately.\n"
        "On the same archived fluxes, the corrected times reduce the prediction errors from 92 to 7 seconds for the\n"
        "deep eclipses and from 97 to 11 seconds for the shallow ones. The 30-minute sampling in S13 is too sparse.",
    )
    for x, lab, url in [
        (0.061, "Roberts (2026)", "https://doi.org/10.5281/zenodo.25149326"),
        (0.255, "MAST time advisory", "https://archive.stsci.edu/hlsp/qlp"),
        (0.497, "Zhou (2024) catalogue", "https://doi.org/10.5281/zenodo.13145789"),
        (0.75, "Survey starting table", "https://doi.org/10.5281/zenodo.25397634"),
    ]:
        fig.text(x, 0.061, lab, color=TEAL, url=url, size=11.6)
    return fig


PAGES = [
    lead,
    interval_figure.recheck,
    replay_note,
    interval_figure.intervals,
    excess_figure.figure,
    *atlas.PAGES[1:],
]

if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=ROOT / "morning-2026-12-19.pdf")
    atlas.build(parser.parse_args().out, PAGES)
