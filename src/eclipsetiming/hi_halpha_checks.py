"""Neighbouring wavelengths, dates, other fibres and stationary-line checks for H-alpha."""

import argparse
from pathlib import Path

import numpy as np
import pandas as pd
from astropy.coordinates import SkyCoord, get_body_barycentric_posvel
from astropy.time import Time

from .core import RESULTS, C, targets, write_csv
from .hi_fetch import TIC
from .hi_halpha import (
    HA,
    STEP,
    K,
    adjusted,
    bank,
    basis,
    fixed_peak,
    gaussian,
    inputs,
    measure,
    nights,
    profiles,
    projected,
    scan,
)
from .hi_rvs_search import PREDICTION


def normalized(obs, data, centres, side=(700, 1200)):
    # Repeat the same calculation at other line centres without loops over pixels.
    x = np.arange(-side[1], side[1] + STEP * 0.5, STEP)
    wing = abs(x) >= side[0]
    design = np.column_stack([np.ones(len(x)), x])
    inv = np.linalg.pinv(design[wing])
    idx = abs(x) <= 450.0
    parts = []
    for row in obs.itertuples():
        w, f, iv, bad = data[f"R{row.lmjm}"]
        v = C * np.log(w) - row.rv_lasp1
        keep = (iv > 0) & (bad == 0)
        desired = C * np.log(centres[:, None]) + x
        if desired.min() < v[keep].min() or desired.max() > v[keep].max():
            raise ValueError("Invalid red-band line window")
        sampled = np.interp(desired, v[keep], f[keep])
        b = sampled[:, wing] @ inv.T
        parts.append(sampled[:, idx] / (b @ design[idx].T))
    return np.stack(parts, axis=1)


def matched(obs, data):
    # Nonoverlap needs about 20 A. The fine grid is deliberately oversampled.
    centres = HA + np.arange(-920, 841) * 0.25
    arr = normalized(obs, data, centres)
    if not np.allclose(arr[920], profiles(obs, data)[0], rtol=1.0e-7):
        raise ValueError("Line grid mismatch")
    q = basis()
    t = projected(bank(obs), q)
    norm = np.sqrt(np.sum(t * t, axis=(1, 2)))
    y = projected(nights(obs) @ arr, q)
    total = np.sqrt(np.sum(y * y, axis=(1, 2)))
    m = y.reshape((len(y), -1)) @ t.reshape((len(t), -1)).T / norm
    pred = np.flatnonzero(K == PREDICTION).item()
    return pd.DataFrame(
        dict(
            angstrom=centres,
            fixed=m[:, pred],
            peak=m.max(axis=1),
            minimum=m.min(axis=1),
            k=K[m.argmax(axis=1)],
            fixed_corr=m[:, pred] / total,
            peak_corr=m.max(axis=1) / total,
            flux_pct=100 * m[:, pred] / norm[pred],
            rms=total / np.sqrt(y.shape[-2] * y.shape[-1]),
        )
    )


def terrestrial(obs):
    o = targets().loc[TIC]
    v = SkyCoord(o.ra, o.dec, unit="deg").cartesian.xyz.value
    t = Time(obs.utc.to_numpy(dtype=str), scale="utc", format="isot")
    _, earth = get_body_barycentric_posvel("earth", t)
    _, sun = get_body_barycentric_posvel("sun", t)
    return v @ (earth.xyz - sun.xyz).to_value("km/s")


def nuisance(obs, y):
    # Unknown constant heliocentric velocity, or stationary in terrestrial wavelengths.
    zero = np.arange(-300.0, 301.0, 2.5)
    rv = obs.rv_lasp1.to_numpy()
    sky = terrestrial(obs)
    g = nights(obs)
    q = basis()
    d = projected(g @ y, q)
    for name, grid, vel in [
        ("solar", zero, zero[:, None] + 0 * rv),
        ("earth", zero, zero[:, None] + sky),
        ("binary", zero, zero[:, None] + obs.shared.to_numpy()),
        ("moving", K, K[:, None] * obs.sine.to_numpy() + obs.shared.to_numpy()),
    ]:
        t = projected(g @ gaussian(vel - rv), q)
        m, a = measure(d, t)
        for side, j in [
            ("best", int(np.argmax(m))),
            ("lowest", int(np.argmin(m))),
            ("zero", int(np.flatnonzero(grid == 0).item())),
        ]:
            yield dict(
                model=name,
                fit=side,
                velocity=grid[j],
                score=m[j],
                strength_pct=100 * a[j],
                corr=m[j] / np.linalg.norm(d),
                after_pct=100 * np.sqrt(np.mean((d - a[j] * t[j]) ** 2)),
            )


def diagnostics(obs, data, refs):
    y = profiles(obs, data)[0]
    for j, n in enumerate(obs.obsid.unique()):
        keep = (obs.obsid != n).to_numpy()
        yield dict(case=f"omit{j + 1}", **fixed_peak(scan(obs[keep], y[keep])))
    for i in range(len(obs)):
        keep = np.arange(len(obs)) != i
        yield dict(case=f"drop{obs.lmjm.iloc[i]}", **fixed_peak(scan(obs[keep], y[keep])))
    for side in [(500, 900), (600, 1000), (1000, 1500), (900, 1900)]:
        y = profiles(obs, data, side=side)[0]
        yield dict(case=f"side{side[0]}", **fixed_peak(scan(obs, y)))
    if refs:
        for f, rv, extra in refs:
            fo = obs.copy()
            fo["rv_lasp1"] = rv.rv_lasp1.to_numpy()
            y = profiles(fo, extra)[0]
            yield dict(case=f"fibre{f}", **fixed_peak(scan(fo, y)))
            # Same wavelength offsets in each control star's rest frame
            # as in the target, instead of the same absolute trajectory.
            fo["shared"] += fo.rv_lasp1 - obs.rv_lasp1
            yield dict(case=f"rest{f}", **fixed_peak(scan(fo, y)))


def run(out):
    obs, data, refs = inputs()
    ranks = []
    tests: list[dict] = []
    alternatives: list[dict] = []
    for name, values in [("native", data), ("field", adjusted(obs, data, refs))]:
        t = matched(obs, values)
        ranks.append(t.assign(data=name))
        target = t.iloc[920]
        outside = t[abs(t.angstrom - HA) >= 20]
        print(name, "target", target.round(4).to_dict())
        print(
            len(outside),
            "control locations",
            {
                k: int((outside[k] > target[k]).sum())
                for k in ["peak", "fixed", "peak_corr", "fixed_corr"]
            },
        )
        tests.extend(
            dict(data=name, **r) for r in diagnostics(obs, values, refs if name == "native" else [])
        )
        alternatives.extend(dict(data=name, **r) for r in nuisance(obs, profiles(obs, values)[0]))
    diag = pd.DataFrame(tests)
    alt = pd.DataFrame(alternatives)
    print(diag[diag.case.str.startswith("omit")].round(4).to_string(index=False))
    print(alt[alt.fit == "best"].round(4).to_string(index=False))
    write_csv(pd.concat(ranks, ignore_index=True), out / "hi-halpha-wavelengths.csv")
    write_csv(diag, out / "hi-halpha-checks.csv")
    write_csv(alt, out / "hi-halpha-alternatives.csv")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out", type=Path, default=RESULTS)
    run(p.parse_args().out)
