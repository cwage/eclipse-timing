"""Generate a single offline reader with measured TESS exposures and early-clock predictions."""

import argparse
import base64
import json
from pathlib import Path

import numpy as np

from .core import DERIVED, ROOT
from .frames import selected, stream

HERE = Path(__file__).parent


def records(folder):
    windows: dict[str, dict] = {}
    clock = selected("clocks")
    for r, d in stream(folder):
        k = f"{r.tic}-{r.sector}"
        group = windows.setdefault(
            k,
            dict(
                tic=r.tic,
                sector=r.sector,
                period=float(clock.loc[clock.tic == r.tic, "period"].iloc[0]),
                mask=np.flatnonzero(d["mask"]).tolist(),
                reference=[],
                eclipses=[],
            ),
        )
        buf = d["images"].astype("<f4", copy=False)
        # Per-event quiet pixels serve only for the optional subtraction display.
        delta = (d["t"] - d["zero"]) * 86400 - d["best_s"]
        out = abs(delta) > 0.075 * group["period"] * 86400
        if out.sum() < 3:
            raise ValueError("Too few baseline exposures")
        quiet = np.nanmedian(buf[out], axis=0)
        group["reference"].append(float(np.nanmax(quiet)))
        change = dict(
            cycle=int(r.cycle),
            t=d["t"].round(9).tolist(),
            f=(100 * d["f"] / d["median"]).round(6).tolist(),
            counts=d["f"].round(5).tolist(),
            flux0=round(d["median"], 5),
            zero=round(d["zero"], 9),
            measured=round(d["best_s"], 4),
            shifts=d["shifts"].round(4).to_dict(),
            frames=base64.b64encode(buf.tobytes()).decode("ascii"),
            quiet=base64.b64encode(quiet.astype("<f4").tobytes()).decode("ascii"),
            outside=int(out.sum()),
        )
        group["eclipses"].append(change)
    for group in windows.values():
        group["peak"] = round(float(np.median(group.pop("reference"))), 4)
        errors = {}
        for key in group["eclipses"][0]["shifts"]:
            errors[key] = round(
                float(np.median([e["measured"] - e["shifts"][key] for e in group["eclipses"]])), 2
            )
        group["errors"] = errors
    return list(windows.values())


def render(folder, archive=DERIVED):
    data = records(archive)
    count = sum(len(d["eclipses"]) for d in data)
    points = sum(len(e["t"]) for d in data for e in d["eclipses"])
    if (len(data), count, points) != (9, 181, 20275):
        raise ValueError("Unexpected number of measurements")
    encoded = json.dumps(data, allow_nan=False, separators=(",", ":"))
    if "<" in encoded:
        raise ValueError("Unexpected markup in data")
    html = (HERE / "viewer.html").read_text()
    html = html.replace("/*VIEWER_SCRIPT*/", (HERE / "viewer.js").read_text())
    html = html.replace("/*EXPOSURES*/", encoded)
    dest = folder / "eclipses.html"
    dest.parent.mkdir(parents=True, exist_ok=True)
    if dest.exists() and dest.read_text() == html:
        print(dest.name, "verified")
        return
    with dest.open("x") as stream_out:
        stream_out.write(html)
    print(dest.name, "created with", count, "eclipses and", points, "exposures")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=ROOT)
    render(parser.parse_args().out)
