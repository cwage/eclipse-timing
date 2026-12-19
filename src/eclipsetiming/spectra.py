"""Read Gaia DR4 epoch RVS transits and estimate independent Ca II line positions."""

import csv
from dataclasses import dataclass

import numpy as np
from astropy.time import Time
from astropy.timeseries import LombScargle
from scipy.ndimage import gaussian_filter1d
from scipy.optimize import minimize_scalar

from .core import BJD0, DAY, DERIVED, RAW, C
from .orbit import design, orbit, solve, summaries

WAVE = 846.0 + 0.025 * np.arange(961)
CA = np.array([850.035, 854.444, 866.452])


def btjd(tcb):
    return Time(np.asarray(tcb), 2455197.5, format="jd", scale="tcb").tdb.jd - BJD0


def product(o, kind, folder=RAW):
    with (folder / f"{o.source_id}-EPOCH_{kind}.csv").open() as f:
        rows = list(csv.DictReader(f))
    if not rows or {r["source_id"] for r in rows} != {o.source_id}:
        raise ValueError(f"Unexpected source for {kind}")
    return rows


def numbers(raw):
    return np.fromstring(raw[1:-1], sep=",")


@dataclass
class Spectra:
    transit: np.ndarray
    t: np.ndarray
    v: np.ndarray
    err: np.ndarray
    flux: np.ndarray
    noise: np.ndarray

    def save(self, tic, folder=DERIVED):
        out = folder / f"spectra-{tic}.npz"
        if not out.exists():
            with out.open("xb") as stream:
                np.savez_compressed(stream, **vars(self))
        else:
            with np.load(out, allow_pickle=False) as z:
                for col, values in vars(self).items():
                    if not np.array_equal(z[col], values, equal_nan=True):
                        raise ValueError(f"Changed {col} for {tic}")

    @classmethod
    def load(cls, tic, folder=DERIVED):
        with np.load(folder / f"spectra-{tic}.npz", allow_pickle=False) as z:
            return cls(**dict(z))


def read_rvs(o, folder=RAW):
    rv = {
        r["transit_id"]: r
        for r in product(o, "PARAMETERS_RVS_SINGLE", folder)
        if r["rv_validity_flag"] == "true" and r["radial_velocity"]
    }
    rows = [
        r
        for r in product(o, "SPECTRUM_RVS", folder)
        if r["is_contaminated"] == "false" and r["transit_id"] in rv
    ]
    rows.sort(key=lambda r: float(r["obs_time_rv"]))
    ids = [r["transit_id"] for r in rows]
    t = np.array([float(r["obs_time_rv"]) for r in rows])
    if len(set(ids)) != len(rows) or any(
        abs(float(rv[i]["obs_time_rv"]) - x) > 0.00001 for i, x in zip(ids, t, strict=True)
    ):
        raise ValueError("Invalid transit match")
    flux = np.stack([numbers(r["flux"]) for r in rows])
    err = np.stack([numbers(r["flux_error"]) for r in rows])
    if flux.shape != (len(rows), len(WAVE)) or flux.shape != err.shape:
        raise ValueError("Unexpected RVS wavelength grid")
    return Spectra(
        np.array(ids, dtype=np.int64),
        btjd(t),
        np.array([float(rv[i]["radial_velocity"]) for i in ids]),
        np.array([float(rv[i]["radial_velocity_error"]) for i in ids]),
        flux,
        err,
    )


def ca_velocity(flux):
    velocity = np.arange(-500.0, 501.0, 2.0)
    waves = CA[:, None] * (1 + velocity[None, :] / C)
    profiles = np.stack([np.interp(waves, WAVE, v) for v in flux])
    n = np.isfinite(profiles).sum(axis=1)
    avg = np.divide(np.nansum(profiles, axis=1), n, out=np.ones_like(n, dtype=float), where=n > 0)
    smooth = gaussian_filter1d(avg, 55 / 2, axis=1)
    use = abs(velocity) <= 250
    return velocity[use][np.argmin(smooth[:, use], axis=1)]


def search(t, v):
    step = 0.1 / np.ptp(t)
    f = np.arange(0.1, 10, step)
    ls = LombScargle(t - t.mean(), v)
    start = f[np.nanargmax(ls.power(f))]
    sol = minimize_scalar(
        lambda x: -ls.power(x),
        bounds=(start - 2 * step, start + 2 * step),
        method="bounded",
        options={"xatol": 1.0e-10},
    )
    return 1 / sol.x, -sol.fun


def clock(o, t, events):
    s = summaries(events, o.name)
    if len(s) < 5:
        raise ValueError("Too few sectors to infer the orbit scale")
    fit = solve(design(o, s.cycle), s.offset)
    z, v = orbit(o, t)
    phase = (t - o.epoch_btjd - (fit[0] + fit[2] * z) / DAY) / (o.inner_days + fit[1] / DAY)
    return 2 * np.pi * (phase - np.rint(phase)), v, fit[2]
