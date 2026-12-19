"""Replay the clip and the timing comparison from the CSV files in Git."""

import io
import tempfile
from contextlib import redirect_stdout
from pathlib import Path

from eclipsetiming import early_checks, original, original_checks, original_figure
from eclipsetiming.core import RESULTS, ROOT, table


def replay(folder):
    with redirect_stdout(io.StringIO()):
        original.run(folder)
        original_checks.run(folder)
        early_checks.run(folder)
    clip = "tic-33445288.png"
    original_figure.make(folder / clip)
    for name in [
        "original-motion",
        "original-depths",
        "original-blocks",
        "original-forecasts",
        "original-clock",
        "early-checks",
        "early-check-events",
    ]:
        path = RESULTS / f"{name}.csv"
        if (folder / path.name).read_bytes() != path.read_bytes():
            raise ValueError(f"Recomputed numbers differ from {path.name}")
    if (folder / clip).read_bytes() != (ROOT / "figures" / clip).read_bytes():
        raise ValueError(f"Recomputed plot differs from {clip}")

    motion = table("original-motion", folder).set_index("label").loc["v_catalog"]
    hours, mins = divmod(round(1440 * motion.p_days), 60)
    print(f"TIC 33445288   {int(motion.n)} Gaia velocities   {hours} h {mins} min")
    events = table("early-check-events", folder)
    selected = events[
        (events.source == "aperture")
        & (events["shape"] == "trapezoid")
        & (events.weight == "sector")
        & (events.training_seasons == 3)
        & (events["mode"] == "fixed")
    ]
    visits = selected.groupby(["tic", "sector"])[["constant", "outer"]].median()
    print("Median signed errors in seconds for the two other systems")
    print(visits.round(1).to_string())
    print(f"Verified seven tables and {clip} against the saved copies.")


if __name__ == "__main__":
    with tempfile.TemporaryDirectory(prefix="eclipse-check-") as temp:
        replay(Path(temp))
