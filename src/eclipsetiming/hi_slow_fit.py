"""Re-estimate the two velocity curves outside the calcium windows."""

import argparse
from dataclasses import replace
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.optimize import least_squares

from .core import DERIVED, PRIMARY, RESULTS, table, targets, write_csv
from .ground import predict_phases
from .hi_photosphere import key
from .hi_slow import positive, setup
from .spectral_tests import blocks


def phase(s):
    t = predict_phases(targets().loc[s.tic], s.t, table("events", DERIVED))[1]
    return -np.sin(2 * np.pi * t)


def optimize(s, tess, variation="free", dual=False, thorough=False, seeds=()):
    """Variable projection with the TESS short phases or the original fast curve."""
    from_tess = phase(s) if tess else np.zeros(len(s.t))
    y = s.data.project(s.data.depth)
    zero = np.zeros_like(y)
    b0 = {"fixed": s.B, "reverse": -s.B, "still": 0.0, "tiny": 0.001 * np.sign(s.B), "free": None}[
        variation
    ]
    base = 20.0 if s.tic == PRIMARY[0] else -5.0

    def parameters(p):
        j = 3
        g = p[0]
        h = g
        if dual:
            h = p[j]
            j += 1
        speed = s.fast
        if tess:
            speed = p[j] * from_tess + p[j + 1] * s.slow
            j += 2
        b = p[j] if b0 is None else b0
        return speed, b, g, h

    def calc(p):
        speed, b, g, h = parameters(p)
        x = s.mapped(0, speed, p[1], g)
        z = s.mapped(1, b * s.slow, p[2], h) if b != 0 else zero
        f, w, _ = positive(y, x, z)
        return (y - f * x - w * z).ravel(), f, w

    low = [base - 65, 2.0, 2.0]
    high = [base + 65, 230.0, 230.0]
    if dual:
        low.append(base - 65)
        high.append(base + 65)
    if tess:
        low.extend([0.0, -12.0])
        high.extend([240.0, 12.0])
    if b0 is None:
        low.append(-12.0)
        high.append(12.0)
    options = []
    choices = [(65.0, 12.0, 4.0), (115.0, 60.0, -4.0)]
    if thorough:
        choices.extend([(60.0, 10.0, -7.0), (70.0, 15.0, 7.0), (150.0, 100.0, -1.5), (60.0, 90.0, 1.5)])
    if variation != "free":
        choices = choices[:2] if thorough else choices[:1]
    initial = []
    for rec in seeds:
        x = [rec["gamma"], rec["width_fast"], rec["width_slow"]]
        if dual:
            x.append(rec["gamma2"])
        if tess:
            x.extend([rec["K"], rec["A"]])
        if b0 is None:
            x.append(rec["B"])
        initial.append(x)
    for wid1, wid2, start in choices:
        init = [base, wid1, wid2]
        if dual:
            init.append(base)
        if tess:
            init.extend([wid1, 0.0])
        if b0 is None:
            init.append(start)
        initial.append(init)
    for init in initial:
        result = least_squares(
            lambda p: calc(p)[0],
            init,
            bounds=(low, high),
            ftol=2e-9,
            diff_step=5e-5,
            x_scale="jac",
            max_nfev=110,
        )
        if result.success:
            options.append(result)
    if not options:
        raise ValueError("No converged fit")
    fit = min(options, key=lambda r: r.cost)
    q = fit.x
    speed, b, g, h = parameters(q)
    err, f, w = calc(q)
    j = 3 + int(dual)
    return dict(
        K=q[j] if tess else np.nan,
        A=q[j + 1] if tess else np.nan,
        B=b,
        gamma=g,
        gamma2=h,
        width_fast=q[1],
        width_slow=q[2],
        strength_fast=f,
        strength_slow=w,
        span_slow=np.ptp(s.slow * b),
        gain=np.sum(y**2) - err @ err,
        rss=err @ err,
        edge=bool(
            (q[1:3] < 2.1).any()
            or (q[1:3] > 229.9).any()
            or abs(b) > 11.99
            or min(f, w) < 0.0001
            or max(f, w) > 2.0
        ),
        tries=len(options),
    )


def settings(tic):
    s = setup(tic)
    for tess in [False, True]:
        for dual in [False, True]:
            for tag in ["still", "fixed", "tiny", "reverse", "free"]:
                yield "base", -1, s, tess, dual, tag
    for cut in [470, 570]:
        yield "cut", cut, setup(tic, cut), True, False, "free"
    if tic == PRIMARY[0]:
        for i, (a, b, m) in enumerate(
            [(5500, 5500, 0), (6500, 6000, 0), (6000, 6500, 0), (6000, 6000, -0.5), (6000, 6000, 0.5)]
        ):
            yield "temperature", i, replace(s, models=(key(a, m), key(b, m))), True, False, "free"
        for i in range(6):
            yield "time", i, s.times(blocks(s.t) != i), True, False, "free"
        for i in range(4):
            yield "wave", i, s.window(s.regions != i), True, False, "free"
        for i in [1, 2, 6, 8]:
            yield "order", i, setup(tic, order=i), True, False, "free"


def run(out):
    rows = []
    for tic in PRIMARY:
        previous: dict[tuple, dict] = {}
        for case, i, s, tess, dual, tag in settings(tic):
            start = []
            if case == "base":
                for (t, u, name), row in previous.items():
                    if (
                        t == tess
                        and (dual or not u)
                        and (name == tag or name == "still" or tag == "free")
                    ):
                        start.append(row)
            result = optimize(s, tess, tag, dual, True, start)
            if case == "base":
                if start and result["gain"] + 0.0002 < max(x["gain"] for x in start):
                    raise ValueError("Missed a nested fit")
                previous[tess, dual, tag] = result
            print(
                tic,
                case,
                i,
                tess,
                dual,
                tag,
                round(result["gain"], 2),
                round(result["B"], 2),
                flush=True,
            )
            rows.append(
                dict(
                    tic=tic,
                    case=case,
                    index=i,
                    tess=tess,
                    dual=dual,
                    model=tag,
                    n=len(s.t),
                    pixels=len(s.wave),
                    template_fast=s.models[0],
                    template_slow=s.models[1],
                    **result,
                )
            )
    d = pd.DataFrame(rows)
    write_csv(d, out / "hi-slow-fit.csv")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out", type=Path, default=RESULTS)
    run(p.parse_args().out)
