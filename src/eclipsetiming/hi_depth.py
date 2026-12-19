"""Measure the light missing from individual eclipses with common timing and coverage cuts."""

import argparse
from dataclasses import dataclass
from functools import lru_cache
from pathlib import Path

import numpy as np
import pandas as pd

from .core import DAY, DERIVED, PRIMARY, RESULTS, table, targets, write_csv
from .ground import predict_phases
from .hi_depth_qlp import EXTRA, SQUARE

BASES = ("local", "narrow", "wave")
LA = (0.0, 0.5)


@dataclass
class Visit:
    tic: int
    sector: int
    source: str
    t: np.ndarray
    phase: np.ndarray
    flux: np.ndarray
    dt: float
    period: float
    width: float

    def __post_init__(self):
        if not (len(self.phase) == len(self.flux) == len(self.t)) or np.any(
            ~np.isfinite(self.phase + self.flux)
        ):
            raise ValueError("Invalid photometry")
        if np.any(np.diff(self.t) <= 0) or abs(np.median(np.diff(self.t)) / self.dt - 1) > 0.002:
            raise ValueError("Cadence mismatch")

    @property
    def dt_phase(self):
        return self.dt / self.period


@dataclass
class Event:
    cycle: float
    x: np.ndarray
    drop: np.ndarray
    dt: float
    noise: float
    middle: float
    t: float


@lru_cache(maxsize=1)
def clock_data():
    return targets(), table("events", DERIVED)


def series(record):
    # Array keys were matched at the original extraction. Alternate apertures use
    # the same samples as the reference whenever all three measurements exist.
    key = record.key
    with (
        np.load(DERIVED / "curves.npz", allow_pickle=False) as ours,
        np.load(DERIVED / "hi-depth-apertures.npz", allow_pickle=False) as more,
    ):
        t = ours[key][:, 0]
        flux = np.column_stack([ours[key][:, 1], more[key]])
        use = np.isfinite(flux).all(axis=1)
        for j, k in enumerate(["medium", "small", "large"]):
            yield k, t[use], flux[use, j]
        with np.load(DERIVED / "hi-depth-other.npz", allow_pickle=False) as other:
            square = other[key]
            for j, k in enumerate(SQUARE):
                yield k, t[use], square[use, j]
    with np.load(DERIVED / "pipeline.npz", allow_pickle=False) as spoc:
        if key + "_ffi" in spoc:
            x = spoc[key + "_ffi"]
            for j, k in [(1, "sap"), (2, "pdc")]:
                yield k, x[:, 0], x[:, j]
    with np.load(DERIVED / "qlp.npz", allow_pickle=False) as qlp:
        if key in qlp:
            q = qlp[key]
            use = q[:, 5] == 1
            q = q[use]
            for j, k in [(6, "qlp"), (7, "qdet")]:
                yield k, q[:, 4], q[:, j]
            with np.load(DERIVED / "hi-depth-other.npz", allow_pickle=False) as other:
                alt = other[key + "_qlp"]
                for j, k in enumerate(EXTRA):
                    yield k, q[:, 4], alt[use, j]


def data(record, methods=None):
    objects, events = clock_data()
    o = objects.loc[record.tic]
    for name, t, y in series(record):
        if methods is not None and name not in methods:
            continue
        keep = np.isfinite(t + y) & (abs(y / np.nanmedian(y) - 1) < 0.25)
        t = t[keep]
        p = predict_phases(o, t, events)[1]
        yield Visit(
            record.tic,
            record.sector,
            name,
            t,
            p,
            y[keep] / np.median(y[keep]),
            record.dt_s / DAY,
            o.inner_days,
            o.sigma_phase,
        )


def distance(q):
    return q - 0.5 * np.rint(2 * q)


def clean_wave(q, y, margin):
    outside = abs(distance(q)) > margin
    angle = q * 2 * np.pi
    w = np.column_stack([np.ones(len(q)), *[f(k * angle) for k in (1, 2) for f in (np.sin, np.cos)]])
    accept = outside.copy()
    for _ in range(3):
        p = np.linalg.lstsq(w[accept], y[accept], rcond=None)[0]
        model = w @ p
        err = y - model
        scale = max(1.0e-5, 1.4826 * np.median(abs(err[accept])))
        accept = outside & (abs(err) < 4 * scale)
    return model


def limits(v, base):
    # Phase half-widths, widened by half an exposure at the edges of the dip.
    core = v.width * 2.65
    side = {"local": 0.163, "narrow": 0.130, "wave": 0.154}[base]
    return core, core + 0.5 * v.dt_phase, side


def intervals(v, base="local", which=LA):
    core, margin, side = limits(v, base)
    dt = v.dt_phase
    wave = clean_wave(v.phase, v.flux, margin) if base == "wave" else np.zeros_like(v.flux)
    y = v.flux - wave
    for cycle in 0.5 * np.arange(np.ceil(2 * v.phase[0]), np.floor(2 * v.phase[-1]) + 1):
        if cycle % 1 not in which:
            continue
        lower, upper = np.searchsorted(v.phase, [cycle - side, cycle + side])
        index = slice(lower, upper)
        x = v.phase[index] - cycle
        residual = y[index]
        outside = abs(x) > margin
        if min((x < -margin).sum(), (x > margin).sum()) < max(2, int(0.52 * (side - margin) / dt)):
            continue
        if len(x) < 7 or x[0] > -core or x[-1] < core:
            continue
        left, right = np.searchsorted(x, [-core, core])
        # Require a complete set of exposures through the integration window.
        region = x[max(0, left - 1) : right + 1]
        if np.max(np.diff(region)) > 1.1 * dt:
            continue
        if np.max(abs(np.diff(region) / dt - 1)) > 0.005:
            raise ValueError("Unexpected integration intervals")
        degree = 1 if base == "wave" else 2
        a = np.polynomial.polynomial.polyvander(x / side, degree)
        accept = outside.copy()
        if accept.sum() < degree + 2:
            continue
        for _ in range(2):
            p = np.linalg.lstsq(a[accept], residual[accept], rcond=None)[0]
            err = residual - a @ p
            scale = max(1.0e-6, 1.4826 * np.median(abs(err[accept])))
            new = outside & (abs(err) < 5 * scale)
            if new.sum() >= degree + 2 and min(sum(new & (x < 0)), sum(new & (x > 0))) >= 2:
                accept = new
        baseline = wave[index] + a @ p
        if baseline.min() < 0.7 or baseline.max() > 1.3:
            raise ValueError("Background interpolation failed")
        loss = 100 * (1 - v.flux[index] / baseline)
        mad = 1.4826 * np.median(abs(loss[accept] - np.median(loss[accept])))
        ok = abs(x) < margin
        if np.max(abs(loss[ok])) > 12:
            continue
        yield Event(
            cycle, x[ok], loss[ok], dt, mad, np.interp(0.0, x, baseline), np.interp(0.0, x, v.t[index])
        )


def integration(e, half, period):
    """Equivalent missing-light time, in seconds, inside the common window."""
    cover = np.minimum(e.x + e.dt / 2, half) - np.maximum(e.x - e.dt / 2, -half)
    cover = np.maximum(cover, 0.0)
    if abs(cover.sum() / (2 * half) - 1) > 0.001:
        raise ValueError("Incomplete eclipse coverage")
    return (cover @ e.drop) * period * DAY / 100


def rows(v, base):
    for e in intervals(v, base):
        yield dict(
            tic=v.tic,
            sector=v.sector,
            source=v.source,
            baseline=base,
            cycle=e.cycle,
            phase=e.cycle % 1,
            t=e.t,
            dt_s=v.dt * DAY,
            n=len(e.x),
            oot=e.middle,
            noise_pct=e.noise,
            area_s=integration(e, 2.65 * v.width, v.period),
        )


def run(out):
    records = []
    for d in table("hi-depth-sectors", DERIVED).itertuples():
        for v in data(d):
            for base in BASES:
                records.extend(rows(v, base))
    frame = pd.DataFrame(records)
    if (
        set(frame.tic) != set(PRIMARY)
        or frame.duplicated(["tic", "source", "baseline", "cycle", "sector"]).any()
    ):
        raise ValueError("Wrong identity or duplicate dip")
    show = frame[(frame.source == "medium") & (frame.baseline == "local")]
    print(show.groupby(["tic", "sector", "phase"]).area_s.agg(["size", "median"]).unstack().round(2))
    write_csv(frame, out / "hi-depth-area.csv")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=RESULTS)
    run(parser.parse_args().out)
