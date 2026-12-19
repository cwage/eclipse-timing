"""Estimate a line position separately on each transit, with no time mean or slow orbit imposed."""

import argparse
from dataclasses import replace
from pathlib import Path

import numpy as np
import pandas as pd

from .core import PRIMARY, RESULTS, write_csv
from .hi_photosphere import RESOLUTION, broaden, templates
from .hi_slow import setup
from .hi_slow_dates import fit_gain
from .hi_slow_period import fast_track

VELOCITY = np.arange(-400.0, 400.1, 0.5)


def evidence(s, v, fast=True):
    """Profile over strengths in a single spectrum at a time, using native samples."""
    d = replace(s.data, motion=False)
    y = d.project(d.depth)
    t, grid = templates("G", s.models[1], RESOLUTION["G"])
    m = np.interp(s.data.x[0] - v[:, None], t, broaden(grid, s.widths[1]))
    basis = d.basis[0]
    if not np.allclose(basis, d.basis):
        raise ValueError("Need common wavelengths for all visits")
    m -= (m @ basis) @ basis.T
    w = d.scale
    a = d.project(s.sampled(0, s.fast)) if fast else np.zeros_like(y)
    aa = np.sum(a * a, axis=1)[:, None] if fast else 1.0
    return fit_gain(
        aa,
        (a @ m.T) * w[:, None],
        np.sum(m * m, axis=1)[None] * w[:, None] ** 2,
        np.sum(y * a, axis=1)[:, None],
        (y @ m.T) * w[:, None],
    )


def variants(s):
    yield "base", s
    if s.tic == PRIMARY[0]:
        yield "drop_red", s.window(s.regions != 3)
        yield "no_iron", s.window(abs(s.wave - 869.175) >= 0.25)
        yield "iron", s.window(abs(s.wave - 869.175) < 0.25, 1)
        yield "narrow", replace(s, widths=(50.0, 2.0))
        yield "wide", replace(s, widths=(50.0, 25.0))
        yield "cut570", setup(s.tic, 570, source="calcium")


def solution(s, fast, limit, z):
    use = abs(VELOCITY) <= limit
    v = VELOCITY[use]
    score = z[:, use]
    j = score.argmax(axis=1)
    pred = s.gamma + s.B * s.slow
    obs = v[j]
    delta = obs - pred
    centre = np.median(obs)
    same = abs(obs - centre)
    miss = abs(delta)
    alt = abs(obs - (2 * s.gamma - pred))
    nearest = np.argmin(abs(v[None] - pred[:, None]), axis=1)
    k = np.arange(len(s.t))
    if np.any(np.diff(s.t) <= 0):
        raise ValueError("Visit ordering changed")
    table = pd.DataFrame(
        dict(
            transit_id=s.transit,
            btjd=s.t,
            signal=s.data.scale,
            fast_kms=s.gamma + s.fast if fast else np.nan,
            prediction=pred,
            observed=obs,
            residual=delta,
            flat_error=same,
            opposite_error=alt,
            gain=score[k, j],
            gain_predicted=score[k, nearest],
            edge=abs(obs) == limit,
        )
    )
    return table, dict(
        median=np.median(miss),
        bias=np.median(delta),
        flat=centre,
        flat_median=np.median(same),
        better=sum(miss < same),
        reverse_median=np.median(alt),
        within10=sum(miss <= 10.0),
        within20=sum(miss <= 20.0),
        n=len(obs),
        edges=sum(abs(obs) == limit),
    )


def run(out):
    rows = []
    stats = []
    for tic in PRIMARY:
        for variant, ref in variants(setup(tic, source="calcium")):
            for mode in ["short", "none", "calcium"]:
                s, fast = fast_track(ref, mode)
                z = evidence(s, VELOCITY, fast)
                for limit in [120, 200, 400]:
                    info = dict(tic=tic, case=variant, fast=mode, limit=limit)
                    d, summary = solution(s, fast, limit, z)
                    rows.append(d.assign(**info))
                    stats.append(dict(**info, **summary))
    r = pd.DataFrame(stats)
    print(r.query("case=='base' and fast=='short'").round(2).to_string(index=False))
    write_csv(r, out / "hi-slow-accuracy.csv")
    write_csv(pd.concat(rows, ignore_index=True), out / "hi-slow-visits.csv")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out", type=Path, default=RESULTS)
    run(p.parse_args().out)
