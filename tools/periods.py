"""Repeat the wider-orbit example from the files in Git, leaving the originals untouched."""

import io
import tempfile
from contextlib import redirect_stdout
from pathlib import Path

from eclipsetiming import (
    free_archive,
    free_compare,
    free_figure,
    free_kepler,
    free_period,
    free_shape,
    free_spectra,
    free_window,
)
from eclipsetiming.core import PRIMARY, ROOT, table


def verify(folder):
    # Remeasuring the light curves is a separate test that needs the full archive.
    extra = {"free-period-light.csv", "free-period-midpoints.csv"}
    manifest = table("manifest", ROOT / "data")
    paths = (ROOT / name for name in manifest.path)
    expected = {p.name: p for p in paths if p.name.startswith("free-period") and p.name not in extra}
    differences = set(expected) ^ {p.name for p in folder.iterdir()}
    if differences:
        raise ValueError(f"Unexpected or missing files in the example: {sorted(differences)}")
    for name, path in expected.items():
        if (folder / name).read_bytes() != path.read_bytes():
            raise ValueError(f"Recomputed {name} differs from {path}")
    tables = sum(p.suffix == ".csv" for p in expected.values())
    plots = sum(p.suffix == ".png" for p in expected.values())
    print(f"Verified {tables} tables, {plots} plots and the offline viewer.")


def summary(folder):
    periods = table("free-period-comparison", folder)
    scores = table("free-period-spectra", folder)
    print("Estimated periods of the wider orbits")
    for tic in PRIMARY:
        fits = periods[(periods.tic == tic) & (periods.grid == "sampled")].set_index("kind")
        best, other = fits.loc["ellipse"], fits.loc["ellipse-other"]
        tests = scores[(scores.tic == tic) & (scores.variant == "base")]
        wins = (tests.ellipse < tests["ellipse-other"]).sum()
        print(
            f"TIC {tic}   TESS eclipse times {best.period_d:.0f} days   Gaia sky motion {best.gaia_d:.0f} days"
        )
        print(
            f"  {best.period_d:.0f} days predicted the calcium lines better than "
            f"{other.period_d:.0f} days in {wins} of {len(tests)} spectra."
        )


def replay(folder):
    print("Fitting the eclipse times and testing the effect of missing observations…", flush=True)
    with redirect_stdout(io.StringIO()):
        free_period.run(folder)
        free_window.run(folder)
        free_kepler.run(folder)
        free_shape.run(folder)
    print("Comparing with Gaia sky motion and other telescopes…", flush=True)
    with redirect_stdout(io.StringIO()):
        free_compare.run(folder)
        free_archive.run(folder)
    print("Testing the orbits against Gaia spectra and drawing the plots…", flush=True)
    with redirect_stdout(io.StringIO()):
        free_spectra.run(folder, folder)
        free_figure.run(folder, folder)
    verify(folder)
    summary(folder)


if __name__ == "__main__":
    with tempfile.TemporaryDirectory(prefix="eclipse-periods-") as temp:
        replay(Path(temp))
