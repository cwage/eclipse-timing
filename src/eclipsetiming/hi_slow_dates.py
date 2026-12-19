"""Do the dates matter? Keep wavelength choices and line shapes fixed to the calcium region."""

import argparse
from pathlib import Path

import numpy as np
import pandas as pd
from astropy.coordinates import SkyCoord, get_body_barycentric_posvel
from astropy.time import Time

from .core import AU, BJD0, DAY, PRIMARY, RESULTS, targets, write_csv
from .hi_photosphere import RESOLUTION, broaden, templates
from .hi_slow import setup
from .orbit import elements, gaia_days, projected

DRAWS = 20000


def fit_gain(aa, ab, bb, ya, yb):
    """Two nonnegative coefficients given the 2 by 2 Gram matrix and data products."""
    fast = np.maximum(ya, 0) ** 2 / aa
    ss = np.where(bb > 1e-10, bb, 1.0)
    slow = np.where(bb > 1e-10, np.maximum(0, yb) ** 2 / ss, 0.0)
    det = aa * bb - ab**2
    x = ya * bb - yb * ab
    z = yb * aa - ya * ab
    joint = (x > 0) & (z > 0) & (det > 1e-10 * aa * ss)
    return np.where(joint, (x * ya + z * yb) / np.where(joint, det, 1.0), np.maximum(fast, slow)) - fast


class Library:
    """Precompute all scalar products. The fitted mean spectrum varies with the track."""

    def __init__(self, s, v, fast=True):
        self.speed = np.asarray(v)
        if self.speed.ndim != 1 or not s.data.motion:
            raise ValueError("Expected a common moving grid")
        t, grid = templates("G", s.models[1], RESOLUTION["G"])
        m = np.interp(s.data.x[0] - s.gamma - self.speed[:, None], t, broaden(grid, s.widths[1]))
        basis = s.data.basis[0]
        if not np.allclose(basis, s.data.basis):
            raise ValueError("Inconsistent continuum projection")
        m -= (m @ basis) @ basis.T
        y = s.data.project(s.data.depth)
        a = s.mapped(0, s.fast)
        w = s.data.scale
        if not fast:
            a = np.zeros_like(y)
        self.aa = np.sum(a * a) if fast else 1.0
        self.ya = np.sum(y * a)
        self.ad = (a @ m.T) * w[:, None]
        self.yd = (y @ m.T) * w[:, None]
        self.norm = m @ m.T
        self.w = w**2

    def gain(self, index):
        i = np.arange(len(self.w))
        k = np.asarray(index)
        if k.ndim != 2 or k.shape[1] != len(i):
            raise ValueError("Each realization needs one shift per date")
        out = []
        for j in range(0, len(k), 512):
            rows = k[j : j + 512]
            gram = self.norm[rows[:, :, None], rows[:, None, :]]
            # Norm after fitting the weighted mean at each wavelength.
            bb = self.norm[rows, rows] @ self.w - ((gram @ self.w) @ self.w) / self.w.sum()
            ab = self.ad[i, rows].sum(axis=1)
            yb = self.yd[i, rows].sum(axis=1)
            out.append(fit_gain(self.aa, ab, bb, self.ya, yb))
        return np.concatenate(out)

    def nearest(self, v):
        delta = np.diff(self.speed)
        if not delta[0] > 0 or not np.allclose(delta, delta[0]):
            raise ValueError("Need an evenly spaced velocity grid")
        i = np.rint((v - self.speed[0]) / delta[0]).astype(int)
        if i.min() < 0 or i.max() >= len(self.speed):
            raise ValueError("Velocity outside scan")
        return self.gain(i)


def clusters(t):
    if np.any(np.diff(t) <= 0):
        raise ValueError("Non-increasing dates")
    return np.cumsum(np.r_[0, np.diff(t) > 1.0]).astype(int)


def shuffled(t, rng, draws=DRAWS):
    """Exchange complete close groups of the same size, retaining observation multiplicity."""
    group = clusters(t)
    sizes = np.bincount(group)
    rows = np.empty((draws, len(t)), dtype=int)
    for size in np.unique(sizes):
        which = np.flatnonzero(sizes[group] == size).reshape(-1, size)
        p = rng.random((draws, len(which))).argsort(axis=1)
        rows[:, which.ravel()] = which[p].reshape(draws, -1)
    return rows


def flip(s, rng, draws=DRAWS):
    group = clusters(s.t)
    a = s.mapped(0, s.fast)
    b = s.mapped(1, s.B * s.slow)
    y = s.data.project(s.data.depth)
    aa, ab, bb = np.sum(a * a), np.sum(a * b), np.sum(b * b)
    f = max(0.0, np.sum(a * y) / aa)
    residual = y - f * a
    signs = (2 * rng.integers(2, size=(draws, group.max() + 1)) - 1)[:, group]
    ya = f * aa + signs @ (a * residual).sum(axis=1)
    yb = f * ab + signs @ (b * residual).sum(axis=1)
    return fit_gain(aa, ab, bb, ya, yb)


def control(s):
    v = s.slow * s.B
    rng = np.random.default_rng(81005 + s.tic)
    bank = Library(s, v)
    observed = bank.gain(np.arange(len(v))[None])[0]
    ix = shuffled(s.t, rng)
    for name, loss in [("shuffle", bank.gain(ix)), ("sign", flip(s, rng))]:
        yield dict(
            method=name,
            groups=len(set(clusters(s.t))),
            draws=len(loss),
            fixed=observed,
            matched=sum(loss >= observed),
            q50=np.quantile(loss, 0.5),
            q95=np.quantile(loss, 0.95),
            q99=np.quantile(loss, 0.99),
            maximum=loss.max(),
        )


def curves(s):
    """Phase and annual comparisons at the predicted shift amplitude."""
    o = targets().loc[s.tic]
    dates = gaia_days(s.t)
    params = elements(o)
    shift = np.arange(-360, 360) / 720
    v = projected(dates[None] + o.period * shift[:, None], params)[1] * s.B
    bank = Library(s, np.arange(-40.0, 40.0001, 0.0625))
    if not np.allclose(v[360], s.slow * s.B):
        raise ValueError("Changed astrometric prediction")
    scale = o.semi_major_axis / o.parallax  # angular ratio in au

    amp = (
        2
        * np.pi
        * scale
        * AU
        * abs(s.B)
        * np.sin(np.deg2rad(o.inclination))
        / (DAY * o.period * np.sqrt(1 - o.eccentricity**2))
    )
    annual = amp * np.sin(2 * np.pi * (shift[:, None] + dates[None] / 365.25))
    pos = SkyCoord(o.ra, o.dec, unit="deg").cartesian.xyz.value
    times = Time(s.t + BJD0, format="jd", scale="tdb")
    _, velocity = get_body_barycentric_posvel("earth", times)
    earth = pos @ velocity.xyz.to_value("km/s")
    changes = np.linspace(-1.0, 1.0, 81)
    for kind, delta, tracks in [
        ("orbit", shift, v),
        ("annual", shift, annual),
        ("earth", changes, changes[:, None] * earth[None]),
    ]:
        gain = bank.nearest(tracks)
        for z, score in zip(delta, gain, strict=True):
            yield dict(mode=kind, shift=z, gain=score)


def run(out):
    stats = []
    details = []
    for tic in PRIMARY:
        s = setup(tic, source="calcium")
        cases = [("all", s), ("cut570", setup(tic, 570, source="calcium"))]
        if tic == PRIMARY[0]:
            for i in range(4):
                cases.extend(
                    [
                        (f"interval{i}", s.window(s.regions == i, 2)),
                        (f"omit{i}", s.window(s.regions != i)),
                    ]
                )
        for name, part in cases:
            info = dict(tic=tic, case=name)
            stats.extend([dict(**info, **x) for x in control(part)])
            if not name.startswith("interval"):
                details.extend([dict(**info, **x) for x in curves(part)])
            print(tic, name, stats[-2]["fixed"], stats[-2]["matched"], stats[-1]["matched"], flush=True)
    write_csv(pd.DataFrame(stats), out / "hi-slow-dates.csv")
    write_csv(pd.DataFrame(details), out / "hi-slow-phase.csv")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out", type=Path, default=RESULTS)
    run(p.parse_args().out)
