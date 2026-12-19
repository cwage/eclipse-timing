"""Rebuild deep-eclipse forecasts from Gaia and the earliest TESS brightness series only."""

import argparse
from dataclasses import dataclass
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.optimize import least_squares, minimize_scalar

from .core import DAY, DERIVED, PRIMARY, RESULTS, table, write_csv
from .gaia_profiles import IDENTIFIERS
from .orbit import orbit, solve
from .profile_timing import locked
from .tess import profile
from .timing import trapezoid

TRAIN = {360951739: (11, 12, 38, 39, 65, 66), 289095474: (18, 19, 25, 52)}
TEST = {360951739: (93, 100), 289095474: (58, 59, 73, 78, 79, 85, 86)}
HALF = 0.14
BOUND = 0.065


def photometry(tic, sector, name, aperture, pipeline, qlp):
    key = f"t{tic}_s{sector}"
    if name == "aperture":
        t, y = aperture[key][:, :2].T
    else:
        if key + "_ffi" in pipeline:
            t, y = pipeline[key + "_ffi"][:, [0, 2]].T
        else:
            if tic != PRIMARY[0] or sector not in (93, 100):
                raise KeyError(key)
            q = qlp[key]
            t, y = q[q[:, 5] == 1][:, [4, 7]].T
        good = np.isfinite(y) & (abs(y / np.nanmedian(y) - 1) < 0.25)
        t, y = t[good], y[good]
    if not np.isfinite(t + y).all() or np.min(np.diff(t)) <= 0:
        raise ValueError("Expected sorted finite light curve")
    return t, 100 * (y / np.median(y) - 1)


def anchor(t, y, p):
    """Find a minimum without reading the original TESS reference period, phase or width."""
    phase = (t - t[0]) / p % 1
    cells = 80
    values = pd.Series(y).groupby(np.floor(phase * cells).astype(int))
    if (values.size() >= 3).sum() < cells // 2:
        raise ValueError("Insufficient phase coverage")
    bin_min = values.median().loc[values.size() >= 3].idxmin()
    return t[0] + p * (bin_min + 0.5) / cells


def learn(t, y, period, epoch):
    """Fit a single symmetric shape in each training sector."""
    phase = (t - epoch) / period
    u = phase - np.rint(phase)
    dt = np.median(np.diff(t)) / period
    use = abs(u) < HALF
    v, flux = u[use], y[use]
    h = np.polynomial.polynomial.polyvander(v / HALF, 2)

    def err(z):
        return flux - h @ z[:3] + z[3] * trapezoid(v - z[4], z[5], z[6], dt)

    r = least_squares(
        err,
        [0, 0, 0, 3, 0, 0.006, 0.04],
        bounds=([-100] * 3 + [0.1, -BOUND, 0.0, 0.004], [100] * 3 + [25, BOUND, 0.04, 0.095]),
        x_scale="jac",
        loss="soft_l1",
        f_scale=0.1,
    )
    if not r.success:
        raise RuntimeError(r.message)
    return dict(
        depth_pct=r.x[3], center=r.x[4], flat=r.x[5], edge=r.x[6], bound=bool(r.active_mask.any())
    )


@dataclass(frozen=True)
class Shape:
    name: str
    flat: float
    edge: float

    def __call__(self, phase, exposure):
        if self.name == "trapezoid":
            return trapezoid(phase, self.flat, self.edge, exposure)
        if self.name != "gaussian":
            raise ValueError(self.name)
        sigma = (2 * self.flat + self.edge) / np.sqrt(8 * np.log(2))
        return profile(phase, sigma, exposure)


class Dip:
    """One common window, refitting the background and nonnegative depth at any fixed shift."""

    def __init__(self, x, y, dt, shape):
        self.x = x
        self.dt = dt
        self.shape = shape
        self.basis = np.linalg.qr(np.polynomial.polynomial.polyvander(x / HALF, 2))[0]
        self.y = self.remove(y)

    def remove(self, z):
        return z - self.basis @ (self.basis.T @ z)

    def loss(self, shift):
        z = self.remove(self.shape(self.x - shift, self.dt))
        h = max(0.0, -(z @ self.y) / max(z @ z, 1e-15))
        v = self.y + h * z
        return v @ v

    def measure(self):
        grid = np.linspace(-BOUND, BOUND, 27)
        i = int(np.argmin([self.loss(value) for value in grid]))
        bounds = (grid[max(0, i - 1)], grid[min(len(grid) - 1, i + 1)])
        r = minimize_scalar(self.loss, method="bounded", bounds=bounds, options={"xatol": 1e-10})
        if not r.success:
            raise RuntimeError(r.message)
        return r.x


def dips(t, y, period, epoch, shape):
    u = (t - epoch) / period
    width = np.median(np.diff(t)) / period
    for cycle in np.unique(np.rint(u).astype(int)):
        i, j = np.searchsorted(u, [cycle - HALF, cycle + HALF])
        x = u[i:j] - cycle
        if len(x) < 8 or x.min() > -0.085 or x.max() < 0.085 or abs(x).min() > 0.035:
            continue
        yield cycle, Dip(x, y[i:j], width, shape)


def measurements(star, data, period, epoch, shape):
    for sector, (t, y) in data.items():
        saved = list(dips(t, y, period, epoch, shape))
        if not saved:
            raise ValueError("No accepted events")
        cycle = np.array([c for c, _ in saved])
        path = orbit(star, epoch + cycle * period)[0]
        for (c, dip), z in zip(saved, path, strict=True):
            shift = dip.measure()
            yield (
                dict(
                    sector=sector,
                    cycle=c,
                    n=len(dip.y),
                    offset_s=shift * period * DAY,
                    z_s=z,
                    bound=abs(shift) > BOUND - 0.00001,
                ),
                dip,
            )


def build(ep, scales):
    """One vote per sector. No observed flux, time or phase from a test visit enters."""
    s = ep.groupby("sector")[["cycle", "z_s", "offset_s"]].median()
    u = s.cycle.to_numpy()
    y = s.offset_s.to_numpy()
    z = s.z_s.to_numpy()
    h = np.column_stack((np.ones(len(u)), u))
    for name, a in scales.items():
        if a is None:
            intercept, slope, a = solve(np.column_stack((h, z)), y)
        else:
            intercept, slope = solve(h, y - a * z)
        yield dict(model=name, epoch_adjust_s=intercept, period_adjust_s=slope, scale=a)


def evaluate(later, fit, period, epoch):
    rows = []
    for r, dip in later:
        for clock in fit:
            pred = (
                clock["epoch_adjust_s"]
                + r["cycle"] * clock["period_adjust_s"]
                + r["z_s"] * clock["scale"]
            )
            if abs(pred) >= BOUND * period * DAY:
                raise ValueError("Forecast outside window")
            rows.append(
                dict(
                    **r,
                    model=clock["model"],
                    forecast_s=pred,
                    predicted_btjd=epoch + r["cycle"] * period + pred / DAY,
                    error_s=r["offset_s"] - pred,
                    fixed_loss=dip.loss(pred / (period * DAY)),
                    best_loss=dip.loss(r["offset_s"] / (period * DAY)),
                )
            )
    return pd.DataFrame(rows)


def run(folder):
    clocks, _ = locked(RESULTS)
    nss = table("nss", DERIVED)
    trimmed = table("broad-fits", RESULTS)
    early, params, tests, shapes = [], [], [], []
    with (
        np.load(DERIVED / "curves.npz", allow_pickle=False) as a,
        np.load(DERIVED / "pipeline.npz", allow_pickle=False) as b,
        np.load(DERIVED / "qlp.npz", allow_pickle=False) as q,
    ):
        for tic in PRIMARY:
            star = nss[(nss.source_id == IDENTIFIERS[tic]) & (nss.solution_type == "Orbital")].iloc[0]
            included = clocks[
                (clocks.tic == tic) & (clocks["mask"] == "all") & (clocks.excluded == -1)
            ].set_index("model")
            period = included.loc["one", "peak_period"]
            scales = dict(
                constant=0.0, one=included.loc["one", "A"], outer=included.loc["outer", "A"], free=None
            )
            if tic == PRIMARY[1]:
                scales["unflagged"] = trimmed.loc[
                    (trimmed.excluded == -1) & (trimmed.model == "outer"), "A"
                ].item()
            for source in ("aperture", "pipeline"):
                train = {k: photometry(tic, k, source, a, b, q) for k in TRAIN[tic]}
                first_t, first_y = train[TRAIN[tic][0]]
                epoch = anchor(first_t, first_y, period)
                forms = pd.DataFrame(
                    [dict(sector=k, **learn(t, y, period, epoch)) for k, (t, y) in train.items()]
                )
                shapes.append(forms.assign(tic=tic, source=source))
                for style in ("trapezoid", "gaussian"):
                    shape = Shape(style, forms.flat.median(), forms.edge.median())
                    tag = dict(tic=tic, source=source, shape=style)
                    d = pd.DataFrame([r for r, _ in measurements(star, train, period, epoch, shape)])
                    early.append(d.assign(**tag))
                    fit = list(build(d, scales))
                    params.append(
                        pd.DataFrame(fit).assign(
                            **tag, epoch=epoch, period=period, flat=shape.flat, edge=shape.edge
                        )
                    )
                    # The clock and shape are now fixed. Open the remaining sectors for evaluation.
                    later = {k: photometry(tic, k, source, a, b, q) for k in TEST[tic]}
                    scores = evaluate(
                        measurements(star, later, period, epoch, shape), fit, period, epoch
                    )
                    tests.append(scores.assign(**tag))
    all_events = pd.concat(tests, ignore_index=True)
    summary = (
        all_events.groupby(["tic", "source", "shape", "sector", "model"])
        .agg(
            events=("cycle", "size"),
            bounds=("bound", "sum"),
            samples=("n", "sum"),
            median_s=("error_s", "median"),
            fixed_loss=("fixed_loss", "sum"),
            best_loss=("best_loss", "sum"),
        )
        .reset_index()
    )
    for name, df in [
        ("shapes", pd.concat(shapes)),
        ("training", pd.concat(early)),
        ("clocks", pd.concat(params)),
        ("events", all_events),
        ("visits", summary),
    ]:
        write_csv(df, folder / f"early-{name}.csv")
    selected = summary[(summary.source == "aperture") & (summary["shape"] == "trapezoid")]
    for field in ["median_s", "fixed_loss"]:
        print(
            selected.pivot(index=["tic", "sector"], columns="model", values=field).round(3).to_string()
        )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=RESULTS)
    run(parser.parse_args().out)
