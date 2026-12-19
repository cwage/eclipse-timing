"""Combine the ten data figures and brief reading notes in a standalone PDF."""

import argparse
from io import BytesIO
from pathlib import Path

import matplotlib as mpl
from matplotlib import pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
from matplotlib.patches import Rectangle

from . import fleming, hpaur_figure, qlp_figure, survey_figure, variation_figure
from .book import endpage, page, rule
from .core import PRIMARY, RESULTS, ROOT, table
from .figures import INK, MUTED, ORANGE, TEAL, fields, spectroscopy, timing, wasp


def lead():
    fig = page(
        "When the eclipses arrive",
        "TESS    /    GAIA                                      OBSERVING NOTES",
    )
    fig.text(
        0.061,
        0.759,
        "Eclipse times track the wider orbit in each system.",
        color=TEAL,
        size=17,
        weight="bold",
    )
    fig.text(
        0.061,
        0.705,
        "Light takes longer to reach us when the eclipsing pair is farther away. Gaia measured a path across the sky.",
        size=12,
    )
    fig.text(
        0.061,
        0.668,
        "Adding its shape to the eclipse clock improved predictions in all 19 TESS sectors. Each test withheld a whole season.",
        size=12,
    )
    data = table("timing", RESULTS).set_index("tic")
    for j, tic in enumerate(PRIMARY):
        d = data.loc[tic]
        x = 0.061 + 0.455 * j
        fig.add_artist(
            Rectangle((x, 0.384), 0.423, 0.228, color="#E9EFEC", transform=fig.transFigure, zorder=-1)
        )
        fig.text(
            x + 0.022, 0.559, f"TIC {tic}     /     {int(d.groups)} seasons", size=11.7, weight="bold"
        )
        fig.text(x + 0.022, 0.482, f"{d.fixed_rms_s:.0f} s", size=26, weight="bold", color=INK)
        fig.text(x + 0.163, 0.484, "→", size=24, color=MUTED)
        fig.text(x + 0.233, 0.482, f"{d.gaia_rms_s:.0f} s", size=26, weight="bold", color=TEAL)
        for offset, txt in [(0.022, "Constant period"), (0.233, "With Gaia’s orbit")]:
            fig.text(x + offset, 0.425, txt, size=10.6, color=MUTED)
    fig.text(
        0.061,
        0.34,
        "Errors are root mean squares of sector medians for deep eclipses. An individual eclipse is less precise.",
        size=10.6,
        color=MUTED,
    )
    fig.text(0.061, 0.263, "Where the evidence stops", size=13.6, weight="bold")
    fig.text(
        0.061,
        0.218,
        "Both stars have a catalogue history. We selected promising systems from archival data. The light may be blended,",
        size=11.8,
    )
    fig.text(
        0.061,
        0.181,
        "and for TIC 289095474 the measured velocity goes the opposite way from the timing prediction. Who saw it first is unclear.",
        size=11.8,
    )
    rule(fig, 0.137)
    fig.text(
        0.061,
        0.079,
        "02–06    The two fields and their clocks       /       07–10    Comparisons       /       11–12    Older data       /       13    Forecasts",
        size=11.3,
        color=TEAL,
        weight="bold",
    )
    return fig


def survey():
    fig = page("What survived the wider search?", "COMPARISON    /    SEVEN FIELDS")
    fig.text(
        0.061,
        0.763,
        "159 stars with large velocity variations      →      97 short periods worth checking      →      7 with enough seasons",
        size=12.4,
        color=TEAL,
        weight="bold",
    )
    fig.text(
        0.061,
        0.702,
        "Deep eclipse timing errors in seconds. Each arrow goes from one constant period to a fit that adds the orbit seen by Gaia.",
        size=11.45,
    )
    d = table("cohort-pixel-fits", RESULTS)
    a = table("cohort-timing", RESULTS).set_index("tic")
    cols = [0.061, 0.224, 0.354, 0.512, 0.685, 0.827]
    for x, label in zip(
        cols, ["TIC", "Seasons", "Outer period", "TARS", "Pixels", "Improved"], strict=True
    ):
        fig.text(x, 0.632, label, color=MUTED, weight="bold", size=11)
    rule(fig, 0.614)
    for j, r in enumerate(d[d.kind == "deep"].itertuples()):
        t = a.loc[r.tic]
        row = [
            str(r.tic),
            str(r.groups),
            f"{t.outer_days:,.0f} days",
            f"{t.fixed_rms_s:,.0f} → {t.wide_rms_s:,.0f}",
            f"{r.fixed_rms_s:.0f} → {r.wide_rms_s:.0f}",
            f"{r.improved} / {r.sectors}",
        ]
        for x, val in zip(cols, row, strict=True):
            fig.text(
                x,
                0.571 - j * 0.046,
                val,
                fontsize=11.6,
                color=TEAL if r.tic == 302133881 else INK,
                weight="bold" if r.tic == 302133881 else "normal",
            )
    rule(fig, 0.262)
    fig.text(
        0.061,
        0.211,
        "TARS and the pixel reduction share exposures. Improved counts refer to pixel sectors. Six stars had a Gaia eclipse flag.",
        size=11.2,
        color=MUTED,
    )
    fig.text(0.061, 0.157, "A misleading example", color=ORANGE, size=12.4, weight="bold")
    fig.text(
        0.061,
        0.115,
        "V2031 Cyg (last row) looks convincing in the deep pixel fits. Its shallow timing error rises from 103 to 529 seconds.",
        size=11.5,
    )
    fig.text(
        0.061,
        0.076,
        "Next are two known triples and a star that emerged after we relaxed the cuts. This sample cannot measure how common triples are.",
        size=11.5,
    )
    return fig


PAGES = [
    lead,
    timing,
    fields,
    qlp_figure.draw,
    spectroscopy,
    variation_figure.figure,
    survey,
    survey_figure.known,
    hpaur_figure.draw,
    survey_figure.active,
    wasp,
    fleming.figure,
    endpage,
]


def build(path, pages=PAGES):
    buf = BytesIO()
    meta = {
        "Title": "When the eclipses arrive",
        "Subject": "TESS and Gaia observing notes, 19 December 2026",
        "CreationDate": None,
        "ModDate": None,
    }
    with mpl.rc_context({"pdf.fonttype": 42}), PdfPages(buf, metadata=meta) as pdf:
        for i, draw in enumerate(pages, 1):
            fig = draw()
            for ax in fig.axes:
                for c in ax.collections:
                    if len(c.get_offsets()) > 1500:
                        c.set_rasterized(True)
            fig.text(0.966, 0.014, f"{i:02} / {len(pages)}", ha="right", size=8.5, color=MUTED)
            pdf.savefig(fig, dpi=175)
            plt.close(fig)
    payload = buf.getvalue()
    if path.exists() and path.read_bytes() == payload:
        print(path.name, "verified")
        return
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("xb") as out:
        out.write(payload)
    print(path.name, "created")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out", type=Path, default=ROOT / "fieldbook.pdf")
    build(p.parse_args().out)
