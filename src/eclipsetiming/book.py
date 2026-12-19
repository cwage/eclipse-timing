"""Make a self-contained reading copy of the results with vector plots."""

import argparse
from io import BytesIO
from pathlib import Path

import matplotlib as mpl
from matplotlib import pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
from matplotlib.lines import Line2D

from .core import PRIMARY, RESULTS, ROOT, table, targets
from .figures import GRID, INK, MUTED, TEAL, fields, spectroscopy, timing, wasp

H = 9.4


def page(title, section):
    fig = plt.figure(figsize=(13.6, H))
    fig.text(0.061, 0.927, section, fontsize=11, color=TEAL, weight="bold")
    fig.text(0.94, 0.927, "19 DECEMBER 2026", fontsize=10.5, color=MUTED, ha="right")
    fig.text(0.06, 0.844, title, fontsize=26, weight="bold")
    return fig


def rule(fig, y):
    fig.add_artist(Line2D([0.061, 0.94], [y, y], transform=fig.transFigure, color=GRID, lw=1))


def paragraph(fig, y, title, body, color=INK):
    fig.text(0.061, y, title, size=14.3, weight="bold", color=color, va="top")
    fig.text(0.061, y - 0.043, body, size=12.4, linespacing=1.45, va="top", color=INK)


def cover():
    summary = table("timing", RESULTS).set_index("tic")
    stars = targets()
    fig = page("Eclipse timing in four TESS fields", "OBSERVING NOTES    /    THE SHORT VERSION")
    fig.text(
        0.061,
        0.775,
        "Two eclipsing pairs run early and late in step with a much larger orbit measured by Gaia.",
        size=15.4,
        weight="bold",
        color=TEAL,
    )
    fig.text(
        0.061,
        0.727,
        "A likely explanation is that each pair orbits a third body. Light has farther to travel when the pair is on the far side.",
        size=12.3,
    )
    x = [0.061, 0.245, 0.395, 0.546, 0.688, 0.832]
    columns = ["TIC", "Inner orbit", "Gaia orbit", "Seasons", "Fixed period", "With Gaia"]
    for xx, label in zip(x, columns, strict=True):
        fig.text(xx, 0.641, label, fontsize=10.8, color=MUTED, weight="bold")
    rule(fig, 0.622)
    for k, tic in enumerate(PRIMARY):
        o, s = stars.loc[tic], summary.loc[tic]
        values = [
            str(tic),
            f"{24 * o.inner_days:.2f} hours",
            f"{o.period:.0f} days",
            f"{s.groups:.0f}",
            f"{s.fixed_rms_s:.0f} s",
            f"{s.gaia_rms_s:.0f} s",
        ]
        for j, (xx, value) in enumerate(zip(x, values, strict=True)):
            fig.text(
                xx,
                0.57 - 0.073 * k,
                value,
                fontsize=14.5,
                weight="bold" if j in (0, 5) else "normal",
                color=TEAL if j == 5 else INK,
            )
    rule(fig, 0.465)
    fig.text(
        0.061,
        0.436,
        "The last two columns give root mean square prediction errors for the median deep eclipse time in each TESS sector.",
        size=10.7,
        color=MUTED,
    )
    paragraph(
        fig,
        0.382,
        "How the comparison works",
        "Set aside a season, fit both clocks to the others, then predict the missing times. Adding Gaia’s orbit reduced\n"
        "the error in all 19 sectors. The targets were selected for promising signals, and several sectors share a season.",
    )
    paragraph(
        fig,
        0.242,
        "What remains open",
        "The individual stars are hard to separate in the spectra. HD 108526 has an intriguing older timing match.\n"
        "TIC 350100733 has too little timing coverage. Prior catalogues contain these systems. Priority is unresolved.",
    )
    rule(fig, 0.107)
    fig.text(
        0.061,
        0.059,
        "Next pages    /    Timing tests     •     TESS pixels     •     Spectra     •     SuperWASP     •     2027 predictions and sources",
        size=11.2,
        color=MUTED,
        weight="bold",
    )
    return fig


def endpage():
    data = table("predictions-2027", RESULTS)
    fig = page("Two tests for 2027", "OBSERVING NOTES    /    PREDICTIONS AND SOURCES")
    for j, (tic, dates) in enumerate(
        zip(PRIMARY, ["13 February – 14 March", "15 November – 14 December"], strict=True)
    ):
        d = data[(data.tic == tic) & (data.planned_sector > 0)]
        offset = d.shift_s.median()
        minutes, seconds = divmod(round(abs(offset)), 60)
        lo, hi = sorted(abs(d.shift_s) / 60)[:: len(d) - 1]
        early = "early" if offset < 0 else "late"
        title = f"TIC {tic}    ·    Sector {int(d.planned_sector.iloc[0])}    ·    {dates}"
        paragraph(
            fig,
            0.772 - 0.146 * j,
            title,
            f"Median prediction relative to the constant-period fit    /    {minutes} min {seconds:02d} s {early}.\n"
            f"The difference ranges from {lo:.1f} to {hi:.1f} minutes across {len(d)} possible primary eclipses.",
            TEAL,
        )
    paragraph(
        fig,
        0.48,
        "What would count",
        "Compare the absolute median signed timing error for each frozen model, with at least five accepted primary\n"
        "eclipses per sector. The dates use planned pointings. Coverage, spacecraft interruptions and sky quality can change.",
    )
    fig.text(
        0.061,
        0.334,
        "The forecast for HD 108526 crosses zero during sector 114. The two clocks will be hard to separate there.",
        fontsize=11.7,
        color=MUTED,
    )
    rule(fig, 0.299)
    fig.text(0.061, 0.26, "Data and prior work", fontsize=13, weight="bold")
    links = [
        ("TESS pixels", "https://mast.stsci.edu/tesscut/"),
        ("TESS-SPOC fluxes", "https://archive.stsci.edu/hlsp/tess-spoc"),
        ("JPL Horizons", "https://ssd-api.jpl.nasa.gov/doc/horizons.html"),
        ("Gaia DR4", "https://gea.esac.esa.int/archive/documentation/GDR4/"),
        ("RAVE DR6", "https://doi.org/10.3847/1538-3881/ab9ab9"),
        ("SuperWASP", "https://exoplanetarchive.ipac.caltech.edu/docs/SuperWASPProcessing.html"),
        ("Bashi & Tokovinin", "https://arxiv.org/abs/2411.17819"),
        ("Zhou catalogue", "https://zenodo.org/records/25402338"),
        ("VULTUR report", "https://skydex.org/vultur-kostov-eb-candidates"),
        ("TESS schedule", "https://heasarc.gsfc.nasa.gov/docs/tess/sector.html"),
    ]
    for k, (label, url) in enumerate(links):
        fig.text(
            0.061 + 0.179 * (k % 5), 0.209 - 0.049 * (k // 5), label, color=TEAL, url=url, fontsize=11.4
        )
    fig.text(
        0.061,
        0.067,
        "Local record    /    eclipse-timing     ·     Methods, credits and analysis order are in docs/. Individual predictions are in results/predictions-2027.csv.",
        fontsize=10.2,
        color=MUTED,
    )
    return fig


def build(path):
    buf = BytesIO()
    meta = {
        "Title": "Eclipse timing in four TESS fields",
        "Subject": "Research notes, 19 December 2026",
        "CreationDate": None,
        "ModDate": None,
    }
    with mpl.rc_context({"pdf.fonttype": 42}), PdfPages(buf, metadata=meta) as pdf:
        for make in [cover, timing, fields, spectroscopy, wasp, endpage]:
            fig = make()
            if make is fields:
                for ax in fig.axes:
                    if len(ax.collections):
                        ax.collections[0].set_rasterized(True)
            pdf.savefig(fig, dpi=175)
            plt.close(fig)
    payload = buf.getvalue()
    if path.exists() and path.read_bytes() == payload:
        print(path.name, "verified")
        return
    path.parent.mkdir(exist_ok=True, parents=True)
    with path.open("xb") as stream:
        stream.write(payload)
    print(path.name, "created")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out", type=Path, default=ROOT)
    build(p.parse_args().out / "morning.pdf")
