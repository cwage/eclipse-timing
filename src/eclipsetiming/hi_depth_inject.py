"""Place the same pair of eclipses on each observed time grid and at off-eclipse phases."""

import argparse
from dataclasses import replace
from pathlib import Path

import numpy as np
import pandas as pd

from .core import DAY, DERIVED, RESULTS, table, write_csv
from .hi_depth import BASES, LA, clean_wave, data, integration, intervals, limits
from .hi_depth_shape import Template, fit


def templates(folder=RESULTS):
    d = table("hi-depth-template", folder)
    result: dict[int, dict] = {}
    for (tic, phase), a in d.groupby(["tic", "phase"]):
        result.setdefault(tic, {})[phase] = (
            Template(a.node.to_numpy(), a.fraction.to_numpy()),
            a.depth.iloc[0],
        )
    return result


def synth(v, ref, place="constant", assume=1.0):
    """A constant light level, an empirical baseline or real quiet-phase photometry."""
    if place == "constant":
        y = np.ones_like(v.flux)
    elif place == "wave":
        y = clean_wave(v.phase, v.flux, limits(v, "local")[1])
    elif place == "quarter":
        y = v.flux
    else:
        raise ValueError(place)
    phase = v.phase - (0.25 if place == "quarter" else 0.0)
    lost = np.zeros(len(phase))
    for phi in LA:
        model, depth = ref[phi]
        x = phase - phi - np.rint(phase - phi)
        lost += model.integrated(x, v.dt_phase * assume) * depth
    return replace(v, phase=phase, flux=y * (1.0 - lost / 100))


def score(v, ref, base, where):
    sample = list(intervals(v, base))
    rows = []
    for k in LA:
        group = [e for e in sample if e.cycle % 1 == k]
        if len(group) < 3:
            raise ValueError("Sampling test lacks eclipses")
        params = fit(group, ref[k][0], v.period)
        areas = [integration(e, v.width * 2.65, v.period) for e in group]
        model, depth = ref[k]
        true_area = model.area() * depth / 100 * v.period * DAY
        minutes = model.fwhm() * v.period * 1440
        rows.append(
            dict(
                tic=v.tic,
                sector=v.sector,
                phase=k,
                baseline=base,
                background=where,
                dt_s=v.dt * DAY,
                depth_in=depth,
                fwhm_in=minutes,
                area_in=true_area,
                depth_pp=params["depth"] - depth,
                fwhm_diff_s=60 * (params["fwhm_min"] - minutes),
                area_diff_s=np.median(areas) - true_area,
                **params,
            )
        )
    return rows


def run(out):
    ref = templates()
    records = []
    for rec in table("hi-depth-sectors", DERIVED).itertuples():
        v = next(data(rec, ["medium"]))
        for where in ["constant", "wave", "quarter"]:
            injected = synth(v, ref[v.tic], where)
            for base in BASES:
                # A quarter-cycle shift leaves actual eclipses in the global
                # wave-training region. Only the disjoint local controls apply.
                if where == "quarter" and base == "wave":
                    continue
                records.extend(score(injected, ref[v.tic], base, where))
        for fraction in [0.98, 1.02]:
            injected = synth(v, ref[v.tic], "constant", fraction)
            records.extend(score(injected, ref[v.tic], "local", f"width-{fraction}"))
    d = pd.DataFrame(records)
    a = d[(d.phase == 0) & (d.baseline == "local")]
    print(
        a.groupby(["tic", "background"])[["depth_pp", "fwhm_diff_s", "area_diff_s"]]
        .agg(["min", "max"])
        .round(4)
        .to_string()
    )
    write_csv(d, out / "hi-depth-inject.csv")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out", type=Path, default=RESULTS)
    run(p.parse_args().out)
