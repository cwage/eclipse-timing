"""Compare finite-date and double-averaged quadrupole projections with the changing profile."""

import argparse
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.optimize import minimize_scalar

from .core import PRIMARY, RESULTS, table, write_csv
from .hi_chord import DEFAULT, Disk, get, params, physical, secular
from .orbit import gaia_days, kepler


def anomaly(o, days):
    """Unwrapped true anomaly, including skipped outer revolutions."""
    e = o.eccentricity
    m = 2 * np.pi * (np.asarray(days) - o.t_periastron) / o.period
    a = kepler(m, e)
    f = np.arctan2(np.sqrt(1 - e * e) * np.sin(a), np.cos(a) - e)
    return f + 2 * np.pi * np.rint((a - f) / (2 * np.pi))


def primitives(o, days):
    """Integrals of 1, cos(2u), sin(2u) against (1+e cos f) df."""
    e = o.eccentricity
    f = anomaly(o, days)
    w = 2 * np.deg2rad(o.arg_periastron)
    a = f + e * np.sin(f)
    b = 0.5 * (np.sin(2 * f + w) + e * (np.sin(3 * f + w) / 3 + np.sin(f + w)))
    c = -0.5 * (np.cos(2 * f + w) + e * (np.cos(3 * f + w) / 3 + np.cos(f + w)))
    return a, b, c


def excursion(row, o, inc, nodes, days):
    """First-order change of sky inclination in degrees up to an arbitrary constant.

    Each node is inner minus outer, radians. The inner plane is held at
    its nominal orientation in the torque. The opposite sense of motion
    on the same apparent plane reverses the observable change.
    """
    i, j = np.deg2rad([inc, o.inclination])
    d = np.atleast_1d(nodes)[:, None]
    x = np.sin(i) * np.sin(d)
    y = np.cos(i) * np.sin(j) - np.sin(i) * np.cos(j) * np.cos(d)
    p = np.cos(d)
    q = np.cos(j) * np.sin(d)
    a, b, c = primitives(o, np.atleast_1d(days))
    amp = 1.5 * row.mass_fraction * row.period / o.period / (1 - o.eccentricity**2) ** 1.5
    return np.rad2deg(0.5 * amp * ((x * p + y * q) * a + (x * p - y * q) * b + (x * q + y * p) * c))


def offsets(g, p, dilution, free):
    """Fit each sector independently, keeping the global radii and intensities fixed."""
    w = g.w**2
    groups = [g.primary, ~g.primary]

    def cost(di):
        pred = g.model(p, dilution, offset=di)
        if free:
            for sel in groups:
                y = pred[sel]
                pred[sel] *= np.dot(y * w[sel], g.y[sel]) / np.dot(y * w[sel], y)
        return np.average((pred - g.y) ** 2, weights=w)

    opt = minimize_scalar(cost, bounds=(-0.6, 0.6), method="bounded", options=dict(xatol=1e-8))
    if not opt.success or abs(opt.x) > 0.58:
        raise ValueError(("Unconstrained inclination", g.tic, g.epochs))
    return opt.x, 1e4 * np.sqrt(opt.fun)


def track(row, o, inc, days, shifts):
    """Equal sector weights. Compare trends after fitting one inclination zero point."""
    nodes = np.arange(8192) * (2 * np.pi / 8192)
    t = (days - np.mean(days)) / 365.25
    slopes = t / (t @ t)
    x = excursion(row, o, inc, nodes, days)
    x -= x.mean(axis=1, keepdims=True)
    s = secular(row, o, inc, nodes)
    y = shifts - shifts.mean()
    rate = slopes @ y

    def rms(q):
        return np.sqrt(np.mean((q - y) ** 2, axis=-1))

    summary = []
    for sign in [1, -1]:
        m = x * sign
        j = int(np.argmin(rms(m)))
        summary.append(
            dict(
                direction=sign,
                required=rate,
                flat_rms=rms(0),
                linear_rms=rms(rate * t),
                secular_max=np.max(abs(s)),
                max_slope=np.max(m @ slopes),
                min_slope=np.min(m @ slopes),
                best_node=np.rad2deg(nodes[j]),
                best_secular=sign * s[j],
                best_slope=m[j] @ slopes,
                best_rms=rms(m[j]),
                max_deviation=np.max(abs(m[j] - (m[j] @ slopes) * t)),
            )
        )
    return summary


def run(out):
    models = table("hi-chord-models", RESULTS)
    clocks = table("hi-depth-series", RESULTS)
    systems, stars = physical()
    all_rows = []
    tracks = []
    for tic in PRIMARY:
        b = get(tic)
        stamps = (
            clocks[
                (clocks.tic == tic)
                & (clocks.phase == 0)
                & (clocks.source == "medium")
                & (clocks.baseline == "local")
            ]
            .set_index("sector")
            .sort_values("btjd")
        )
        days = gaia_days(stamps.btjd.to_numpy())
        o = stars.loc[tic]
        mass = systems.loc[tic]
        angles = np.linspace(-np.pi, np.pi, 23)
        for m in models[(models.tic == tic) & (models.variant == "angle")].itertuples():
            full = excursion(mass, o, m.inc, angles, np.array([days[0], days[0] + o.period]))
            if not np.allclose(
                np.diff(full, axis=1).ravel() * 365.25 / o.period,
                secular(mass, o, m.inc, angles),
                atol=1.0e-10,
                rtol=0,
            ):
                raise ValueError("Inconsistent secular limit")
            for free in [False, True]:
                tag = dict(tic=tic, dilution=m.dilution, free=free, boundary=m.boundary)
                vals = []
                for sector in stamps.index:
                    g = Disk(b[b.sector == sector])
                    di, rms = offsets(g, params(m), m.dilution, free)
                    vals.append(di)
                    all_rows.append(dict(**tag, sector=sector, offset_deg=di, rms_ppm=rms))
                for a in track(mass, o, m.inc, days, np.array(vals)):
                    tracks.append(dict(**tag, **a))
    results = pd.DataFrame(tracks)
    print(results[results.tic.map(DEFAULT) == results.dilution].round(5).to_string(index=False))
    write_csv(pd.DataFrame(all_rows), out / "hi-torque-offsets.csv")
    write_csv(results, out / "hi-torque.csv")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out", type=Path, default=RESULTS)
    run(p.parse_args().out)
