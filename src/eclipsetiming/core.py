"""Identifiers, units and input tables. Preserve Gaia source IDs exactly."""

from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
REFERENCE = ROOT / "data/reference"
RAW = ROOT / "data/raw"
DERIVED = ROOT / "data/derived"
RESULTS = ROOT / "results"
DAY = 86400.0
BJD0 = 2457000.0
C = 299792.458  # km/s
AU = 149597870.7  # km
PRIMARY = (360951739, 289095474)
SPARSE = (350100733, 135422623)
TARGETS = PRIMARY + SPARSE


def table(name: str, folder: Path = REFERENCE) -> pd.DataFrame:
    return pd.read_csv(
        folder / (name + ".csv"),
        dtype={"source_id": str, "transit_id": str, "identifier": str, "wide_id": str, "narrow_id": str},
        float_precision="round_trip",
    )


def targets() -> pd.DataFrame:
    return table("targets").set_index("tic").loc[list(TARGETS)]


def cutout(tic: int, sector: int) -> Path:
    return RAW / f"tic{tic}-s{sector:04d}.fits"


def ephemeris(sector: int) -> Path:
    return RAW / f"s{sector:04d}-icrf.txt"


def write_csv(data: pd.DataFrame, file: Path) -> None:
    """Create a table once. A changed result needs a separate output directory or version."""
    file.parent.mkdir(exist_ok=True, parents=True)
    text = data.to_csv(index=False, float_format="%.12g", lineterminator="\n")
    if file.exists() and file.read_text() == text:
        return
    with file.open("x") as stream:
        stream.write(text)
