"""Current illustrated reading copy, including the independent spectral inputs and their limits."""

import argparse
from pathlib import Path

from . import atlas, digest, flags_figure, line_figure, transfer_figure, visibility_figure
from .book import page, paragraph, rule
from .core import PRIMARY, RESULTS, ROOT, table
from .figures import INK, MUTED, ORANGE, TEAL


def heading_row(fig, y, x, labels):
    for pos, label in zip(x, labels, strict=True):
        fig.text(pos, y, label, size=11.6, weight="bold", color=MUTED)


def row(fig, y, x, values, accent):
    for i, (pos, val) in enumerate(zip(x, values, strict=True)):
        fig.text(
            pos,
            y,
            val,
            size=14.2,
            color=TEAL if i == accent else INK,
            weight="bold" if i in (0, accent) else "normal",
        )


def cover():
    fig = page("When the eclipses arrive", "MORNING NOTES     /     TESS   +   GAIA")
    paragraph(
        fig,
        0.773,
        "The light takes longer to reach us on the far side of an orbit.",
        "A pair of stars can keep a steady rhythm and still look early or late as it moves around a third body. In two fields,\n"
        "speeds inferred from Gaia spectra predict the swing in eclipse times measured by TESS. Both stars have prior catalogue entries.",
        TEAL,
    )
    rule(fig, 0.626)
    x = [0.061, 0.247, 0.403, 0.570, 0.741]
    heading_row(
        fig, 0.575, x, ["TIC", "Constant period", "One spectrum", "Two spectra", "Fit to TESS times"]
    )
    result = table("profile-timing", RESULTS)
    for i, tic in enumerate(PRIMARY):
        q = result[(result.tic == tic) & (result["mask"] == "all") & (result.kind == "deep")].set_index(
            "model"
        )
        a = q.loc["outer"]
        values = [a.linear_rms_s, q.loc["one", "gaia_rms_s"], a.gaia_rms_s, a.fit_rms_s]
        row(fig, 0.518 - 0.053 * i, x, [str(tic), *[f"{v:.0f} s" for v in values]], 3)
    rule(fig, 0.427)
    fig.text(
        0.061,
        0.382,
        "RMS error in the median deep eclipse time per visit. Each test sets aside a whole TESS observing season.",
        size=11.6,
    )
    fig.text(
        0.061,
        0.345,
        "The other seasons set the short clock. In the middle columns, Gaia alone sets the size and direction of the delay.",
        size=11.5,
        color=MUTED,
    )
    paragraph(
        fig,
        0.278,
        "Three spectra carry much of the second result.",
        "The two-spectrum model improves on a constant period in all 19 visits. In the second field it depends on three\n"
        "unusually broad spectra. Leave those out of the valid sample and the predicted swing reverses. The timing result\n"
        "is stronger than the identification of the stars. The tests use existing data and leave discovery priority open.",
        ORANGE,
    )
    rule(fig, 0.105)
    fig.text(
        0.061,
        0.055,
        "02–05    Spectra and timing     /     06–11    Main fields     /     12–15    Archive clocks     /     16–21    Comparisons     /     22    Predictions",
        size=10.8,
        color=MUTED,
    )
    return fig


def limits():
    fig = page("What does the width tell us?", "SPECTROSCOPY    /    INTERPRETATION")
    paragraph(
        fig,
        0.78,
        "Two sets of absorption lines can overlap.",
        "When their speeds separate, one dip in the spectrum can grow wider. Its centre can still follow whichever star\n"
        "contributes more to the line. A velocity measured at that centre can move opposite to the eclipsing pair.",
        TEAL,
    )
    paragraph(
        fig,
        0.623,
        "Fit the changing shape, then test other dates.",
        "We used three calcium lines in 29 and 39 Gaia spectra. We estimated a short period and fitted one shape moving\n"
        "on both orbits and another moving only on the long orbit. Compared with one shape, the error in predicting the\n"
        "spectra fell by 4.4% and 1.5% in squared error. A third visible profile hurt predictions in both fields.",
    )
    paragraph(
        fig,
        0.438,
        "An older spectrum favours a single profile.",
        "Gaia measures the broadening another way from the same spectra. The model predicts much of its variation.\n"
        "Removing three extreme widths changes that result on page 3. In the other field, an older RAVE observation fits\n"
        "one shape better. On four of ten comparison stars the extra slow profile improves predictions of the spectra.",
    )
    paragraph(
        fig,
        0.255,
        "Predicting the whole schedule is harder.",
        "Using only Gaia for the short period, starting time and changing delay misses the deep eclipses by about 25 and\n"
        "10 minutes RMS. The errors in seconds on page 1 require a period and starting time fitted to TESS. We chose the\n"
        "stars and developed the models after seeing data from both telescopes.",
    )
    rule(fig, 0.094)
    fig.text(
        0.061,
        0.049,
        "The timing model on page 6 fits the delay to TESS. Pages 9 and 14 show velocities measured from the combined light.",
        size=10.7,
        color=MUTED,
    )
    return fig


def signed_time(seconds):
    minutes, rest = divmod(round(abs(seconds)), 60)
    return f"{'+' if seconds >= 0 else '−'}{minutes}m {rest:02d}s"


def future():
    fig = page("A test with new light", "PREDICTIONS    /    2027")
    paragraph(
        fig,
        0.774,
        "The clearest disagreement is in November and December.",
        "For TIC 289095474 the spectral models differ by almost fourteen minutes. The table gives median deep eclipse\n"
        "times relative to the same constant clock. A minus sign means early. These are predictions for planned visits.",
        TEAL,
    )
    x = [0.061, 0.222, 0.407, 0.567, 0.738]
    heading_row(
        fig, 0.606, x, ["TIC", "Sector and dates", "One spectrum", "Two spectra", "Fit to TESS times"]
    )
    data = table("predictions-profiles", RESULTS)
    for j, (tic, window) in enumerate(
        zip(PRIMARY, ["114    Feb 13 – Mar 14", "124    Nov 15 – Dec 14"], strict=True)
    ):
        sel = data[(data.tic == tic) & (data.planned_sector > 0)]
        values = sel[["one_shift_s", "outer_shift_s", "shift_s"]].median()
        row(fig, 0.552 - 0.054 * j, x, [str(tic), "", *[signed_time(v) for v in values]], 3)
        fig.text(x[1], 0.552 - 0.054 * j, window, size=11.2)
    rule(fig, 0.456)
    d = table("predictions-364112579", RESULTS)
    shift = d[(d.planned_sector == 114) & (d.kind == "deep")].shift_s.median()
    fig.text(
        0.061,
        0.403,
        f"TIC 364112579    /    Sector 114    /    Gaia’s single velocities predict the deep eclipse about {abs(shift):.0f} seconds early.",
        weight="bold",
        size=12.1,
    )
    fig.text(
        0.061,
        0.361,
        "For HD 108526 the clocks nearly coincide during this visit. Coverage and usable exposure times depend on the mission.",
        size=11.4,
    )
    fig.text(
        0.061,
        0.302,
        "Use the same accepted events for each clock. With at least five deep eclipses, compare the absolute value of the",
        size=11.8,
    )
    fig.text(
        0.061,
        0.264,
        "median signed timing error. Score the original and supplementary tests separately. The observations are still to come.",
        size=11.6,
    )
    rule(fig, 0.226)
    links = [
        ("TESS data", "https://mast.stsci.edu/tesscut/"),
        ("Gaia DR4", "https://gea.esac.esa.int/archive/documentation/GDR4/"),
        ("JPL Horizons", "https://ssd-api.jpl.nasa.gov/doc/horizons.html"),
        ("RAVE DR6", "https://doi.org/10.3847/1538-3881/ab9ab9"),
        ("SuperWASP", "https://exoplanetarchive.ipac.caltech.edu/docs/SuperWASPProcessing.html"),
        ("TESS schedule", "https://heasarc.gsfc.nasa.gov/docs/tess/sector.html"),
        ("TESS-SPOC", "https://archive.stsci.edu/hlsp/tess-spoc"),
        ("Zhou (2024)", "https://zenodo.org/records/13145789"),
        ("Bashi & Tokovinin", "https://arxiv.org/abs/2411.17819"),
        ("HP Aur", "https://arxiv.org/abs/1310.3856"),
    ]
    for k, (text, href) in enumerate(links):
        fig.text(0.061 + 0.18 * (k % 5), 0.176 - 0.048 * (k // 5), text, color=TEAL, url=href, size=11.4)
    fig.text(
        0.061,
        0.054,
        "Local record    /    eclipse-timing      ·      MORNING.md, docs/sources.md, docs/decisions.md and results/predictions*.csv",
        color=MUTED,
        size=10.7,
    )
    return fig


PAGES = [
    cover,
    transfer_figure.figure,
    flags_figure.figure,
    line_figure.figure,
    limits,
    *atlas.PAGES[1:6],
    visibility_figure.figure,
    *digest.PAGES[1:5],
    *atlas.PAGES[6:-1],
    future,
]

if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=ROOT / "eclipse-timing.pdf")
    atlas.build(parser.parse_args().out, PAGES)
