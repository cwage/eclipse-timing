"""Measure the held LAMOST exposures at their native wavelengths."""

from dataclasses import dataclass

import numpy as np
from scipy.ndimage import gaussian_filter1d, maximum_filter1d, median_filter
from scipy.optimize import minimize

from .core import C
from .hi_mrs_relative import BLOCKS
from .hi_photosphere import RESOLUTION, broaden, templates


@dataclass
class Piece:
    arm: str
    lmjm: int
    x: np.ndarray
    wave: np.ndarray
    columns: np.ndarray
    weight: np.ndarray
    basis: np.ndarray
    y: np.ndarray

    def project(self, values):
        w = values * self.weight
        return w - self.basis @ (self.basis.T @ w)

    def line(self, model, rv, width, resolution=None):
        a, b = templates(self.arm, model, resolution or RESOLUTION[self.arm])
        pred = np.interp(self.x - rv, a, broaden(b, width))
        return self.project(pred)

    def expectation(self, r, shift=0.0, resolution=None):
        x = self.line(r.k1, r.velocity1 + shift, r.width1, resolution)
        if r.model == "one":
            return x[:, None]
        y = self.line(r.k2, r.velocity2 + shift, r.width2, resolution)
        return np.column_stack([x, y])


def spikes(arr, limit):
    _, flux, ivar, mask = np.asarray(arr, float)
    excess = (flux - median_filter(flux, size=31)) * np.sqrt(ivar)
    hits = (mask == 0) & (excess > limit)
    return maximum_filter1d(hits, 9).astype(bool)


def measurements(arr, arm, lmjm, exclude=False, equal=False, limit=None):
    wave, flux, ivar, mask = np.asarray(arr, float)
    x = C * np.log(wave)
    if not np.all(np.diff(x) > 0):
        raise ValueError("Wavelength order")
    good = (ivar > 0) & (mask == 0) & np.isfinite(flux)
    if limit is not None:
        good &= ~spikes(arr, limit)
    if good.sum() < 2000:
        raise ValueError("Insufficient samples")
    sigma = 600 / np.median(np.diff(x))
    f = np.interp(x, x[good], flux[good])
    continuum = gaussian_filter1d(f, sigma)
    blocks = [z for z in BLOCKS[arm] if not (exclude and arm == "B" and z == 5150)]
    used = np.zeros(len(x), bool)
    cols = []
    block = np.zeros(len(x), int)
    for start in blocks:
        sel = (wave >= start) & (wave < start + 50) & good & (continuum > 0)
        if sel.sum() < 180:
            raise ValueError(("Short wavelength block", start, sel.sum()))
        cols.extend([sel, sel * ((wave - start) / 25 - 1)])
        used |= sel
        block[sel] = start
    for key in [wave, flux, ivar, continuum]:
        if not np.isfinite(key[used]).all():
            raise ValueError("Invalid LAMOST bin")
    w = (np.sqrt(ivar) * continuum)[used]
    if equal:
        w[:] = np.median(w)
    basis = np.linalg.qr(np.column_stack(cols)[used] * w[:, None])[0]
    p = Piece(arm, lmjm, x[used], wave[used], block[used], w, basis, np.array([]))
    p.y = p.project(1 - flux[used] / continuum[used])
    return p


def fixed(y, x):
    q = x @ x
    if q <= 1.0e-18:
        raise ValueError("Zero input profile")
    weight = max(0.0, (y @ x) / q)
    return dict(
        factor=weight,
        gain=weight * weight * q,
        norm=np.sqrt(q),
        score=y @ x / np.sqrt(q),
        corr=(y @ x) / np.sqrt((y @ y) * q),
        rss=np.sum((y - weight * x) ** 2),
        baseline=y @ y,
    )


def search(pieces, model, velocity=(-400.0, 400.0)):
    grid = np.arange(velocity[0], velocity[1] + 0.1, 10.0)
    y = np.concatenate([p.y for p in pieces])

    def match(params):
        v, w = params
        x = np.concatenate([p.line(model, v, w) for p in pieces])
        return fixed(y, x)

    def loss(params):
        return -match(params)["score"]

    opts = []
    for width in [15.0, 75.0, 155.0]:
        values = np.array([loss([v, width]) for v in grid])
        j = values.argmin()
        sol = minimize(
            loss,
            [grid[j], width],
            method="Powell",
            bounds=[(max(velocity[0], grid[j] - 24), min(velocity[1], grid[j] + 24)), (2.0, 230.0)],
            options={"xtol": 0.015, "ftol": 1e-6},
        )
        if sol.success:
            opts.append(sol)
    if not opts:
        raise ValueError("Velocity optimization failed")
    best = min(opts, key=lambda f: f.fun)
    v, w = best.x
    return dict(velocity=v, width=w, **match(best.x))
