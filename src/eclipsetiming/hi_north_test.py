"""Direct one- and two-profile predictions for the three LAMOST integrations."""

import argparse
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.optimize import nnls

from .core import DERIVED, RESULTS, table, write_csv
from .hi_north_control import neighbour
from .hi_north_data import load, locked_predictions
from .hi_north_fit import fixed, measurements, search
from .hi_photosphere import key

SAMPLES = ["best", "night"]
GROUP = ["mask", "motion", "first", "second", "metal"]


def original(p):
    return p[p["mask"].eq("all") & p.motion & p["first"].eq(6500) & p["second"].eq(7600) & p.metal.eq(0)]


def data(arrays, arm, sample, limit=None, exclude=False, equal=False):
    d = table("hi-north-times", DERIVED)
    if sample == "best":
        d = d[d.signal]
    elif sample != "night":
        d = d[d.lmjm == int(sample)]
    if len(d) == 0:
        raise ValueError("Unknown integration")
    return [measurements(arrays[f"{arm}3_{k}"], arm, k, exclude, equal, limit) for k in d.lmjm]


def offsets():
    d = table("hi-north-offsets", RESULTS)
    use = d[(d.selection == "correlated") & (d.reference == "catalogue")]
    if use.n.min() < 6:
        raise ValueError("Insufficient comparison stars")
    return {(r.arm, r.lmjm): r.shift for r in use.itertuples()}


def expected(pieces, rows, correction=None, resolution=None, delta=0.0):
    y = np.concatenate([r.y for r in pieces])
    parts = []
    for p in pieces:
        s = rows[(rows.arm == p.arm) & (rows.lmjm == p.lmjm)]
        if len(s) != 1:
            raise ValueError(("Expected one prediction per spectrum", len(s)))
        row = s.iloc[0]
        shift = delta + (correction[(p.arm, p.lmjm)] if correction else 0.0)
        parts.append(p.expectation(row, shift, resolution))
    cols = np.vstack(parts)
    f = rows.fraction.unique().item()
    x = cols @ np.array([f, 1 - f])[: cols.shape[1]]
    return y, x, cols


def fit_shape(pieces, rows, arrays, zero, resolution=None):
    y, x, columns = expected(pieces, rows, zero, resolution)
    main = fixed(y, x)
    scale, rnorm = nnls(columns, y)
    nearby = np.concatenate([neighbour(p, arrays[f"{p.arm}2_{p.lmjm}"]) for p in pieces])
    ext, noise = nnls(np.column_stack((x, nearby)), y)
    f = rows.fraction.unique().item()
    return dict(
        **main,
        expected_fraction=f,
        fraction=scale[0] / scale.sum() if scale.sum() else np.nan,
        free_gain=y @ y - rnorm**2,
        neighbour_gain=y @ y - noise**2,
        neighbour_scale=ext[1],
        retained_scale=ext[0],
        samples=len(y),
        shape_norm=x @ x,
    )


def compare(pieces, d, arrays, correction=None, resolution=None):
    results = {}
    for name, rows in d.groupby("model"):
        results[name] = fit_shape(pieces, rows, arrays, correction, resolution)
    first, second = results["one"], results["outer"]
    diff = {
        "delta_" + label: second[label] - first[label]
        for label in ("gain", "free_gain", "neighbour_gain")
    }
    return dict(
        **diff,
        **{"one_" + k: v for k, v in first.items()},
        **{"outer_" + k: v for k, v in second.items()},
    )


def variants():
    yield "native", None, False, False, False, None
    yield "native_zero", None, False, False, True, None
    for limit in (5, 6, 8):
        yield f"mask{limit}", limit, False, False, False, None
    yield "mask6_zero", 6, False, False, True, None
    yield "without_Mg", 6, True, False, False, None
    yield "equal", 6, False, True, False, None
    yield "resolution_low", 6, False, False, False, 6500
    yield "resolution_high", 6, False, False, False, 8500


def scans(d, arrays):
    z = offsets()
    for arm in "BR":
        sub = d[d.arm == arm]
        for sample in SAMPLES:
            for label, limit, exclude, equal, correct, resolution in variants():
                pieces = data(arrays, arm, sample, limit, exclude, equal)
                chosen = sub if label in ["native", "mask6"] else original(sub)
                for values, rows in chosen.groupby(GROUP):
                    res = compare(pieces, rows, arrays, z if correct else None, resolution)
                    yield dict(
                        arm=arm,
                        sample=sample,
                        variant=label,
                        **dict(zip(GROUP, values, strict=True)),
                        **res,
                    )


def free(arrays):
    for arm in "BR":
        for sample in [*SAMPLES, "84743709", "84743732"]:
            for limit in (None, 6):
                p = data(arrays, arm, sample, limit)
                for t in [5200, 6500, 7600, 8000]:
                    info = search(p, key(t))
                    yield dict(arm=arm, sample=sample, limit=limit, temp=t, **info)


def outliers(arrays):
    rows = []
    for arm in "BR":
        a = data(arrays, arm, "night")
        b = data(arrays, arm, "night", 6)
        for p, q in zip(a, b, strict=True):
            rows.append(
                dict(
                    arm=arm,
                    lmjm=p.lmjm,
                    samples=len(p.y),
                    omitted=len(p.y) - len(q.y),
                    max_error=np.max(abs(p.y)),
                    max_wave=p.wave[abs(p.y).argmax()],
                    after=np.max(abs(q.y)),
                    std_before=np.std(p.y),
                    std_after=np.std(q.y),
                )
            )
    return pd.DataFrame(rows)


def run(out):
    arrays = load()
    pred = locked_predictions()
    tests = pd.DataFrame(scans(pred, arrays))
    spikes = outliers(arrays)
    velocity = pd.DataFrame(free(arrays))
    print(spikes.round(2).to_string(index=False))
    print(
        original(tests)
        .query("variant in ['native','mask6','without_Mg']")
        .iloc[:, :11]
        .round(2)
        .to_string(index=False)
    )
    print(velocity.query("limit==6 and temp==7600").round(3).to_string(index=False))
    write_csv(tests, out / "hi-north-test.csv")
    write_csv(velocity, out / "hi-north-velocity.csv")
    write_csv(spikes, out / "hi-north-spikes.csv")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out", type=Path, default=RESULTS)
    run(p.parse_args().out)
