"""Fit depth, time and duration using a symmetric template with finite exposure integration."""

import argparse
from dataclasses import dataclass
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.interpolate import PchipInterpolator
from scipy.optimize import brentq, least_squares

from .core import DAY, DERIVED, PRIMARY, RESULTS, table, targets, write_csv
from .hi_depth import BASES, LA, data, intervals


@dataclass
class Template:
    x: np.ndarray
    y: np.ndarray

    def __post_init__(self):
        self.spline = PchipInterpolator(self.x, self.y, extrapolate=False)
        self.anti = self.spline.antiderivative()

    def point(self, x):
        return self.spline(np.clip(x, self.x[0], self.x[-1]))

    def integrated(self, x, dt, shift=0.0, stretch=1.0):
        """Phase arguments and box width. A wider eclipse has the same central depth."""
        left = np.clip((x - shift - dt / 2) / stretch, self.x[0], self.x[-1])
        right = np.clip((x - shift + dt / 2) / stretch, self.x[0], self.x[-1])
        return (self.anti(right) - self.anti(left)) * stretch / dt

    def fwhm(self):
        return 2 * brentq(lambda t: self.point(t) - 0.5, 0, self.x[-1])

    def area(self):
        return self.anti(self.x[-1]) - self.anti(self.x[0])


def train(tic, phase, events, width, n=22):
    if len(events) < 10:
        raise ValueError(("Missing fast cadences", tic, phase, len(events)))
    # Estimate the even shape with linear interpolation basis functions. Integrate
    # each basis over the actual exposure to avoid convolving the template twice.
    h = 2.65 * width / n
    x = np.concatenate([e.x for e in events])
    dt = np.concatenate([np.full_like(e.x, e.dt) for e in events])
    y = np.concatenate([e.drop for e in events])
    nodes = np.arange(n)
    a = np.zeros((len(x), n))
    for f in (np.arange(11) + 0.5) / 11 - 0.5:
        u = abs((x + dt * f) / h)
        a += np.maximum(1.0 - abs(u[:, None] - nodes), 0.0) / 11
    p = np.linalg.lstsq(a, y, rcond=None)[0]
    for _ in range(3):
        err = y - a @ p
        spread = max(0.01, 1.4826 * np.median(abs(err)))
        w = 1 / np.sqrt(1 + (err / (3 * spread)) ** 2)
        p = np.linalg.solve((a.T * w) @ a, (a.T * w) @ y)
    # Set the template to zero at the outermost knot. Permit fluctuations in the wings.
    if p[0] <= 0 or np.argmax(p) > 3:
        raise ValueError("Unrecognized eclipse")
    q = np.r_[p / p[0], 0.0]
    return Template(np.arange(-n, n + 1) * h, np.r_[q[:0:-1], q]), p[0]


def reference(tic, table_in=None, base="local"):
    o = targets().loc[tic]
    if table_in is None:
        table_in = table("hi-depth-sectors", DERIVED)
    frames = table_in[(table_in.tic == tic) & (table_in.dt_s < 240)]
    e = []
    for rec in frames.itertuples():
        v = next(data(rec, ["medium"]))
        e.extend(intervals(v, base))
    return {k: train(tic, k, [u for u in e if u.cycle % 1 == k], o.sigma_phase) for k in LA}


def fit(sample, template, period):
    """Soft-L1 fit. Return linearized event-cluster uncertainties to measure repeatability."""
    n = len(sample)
    if n < 3:
        raise ValueError(("Few complete events", n))
    t = np.concatenate([e.x for e in sample])
    dt = sample[0].dt
    y = np.concatenate([e.drop for e in sample])
    group = np.repeat(np.arange(n), [len(e.x) for e in sample])
    if any(e.dt != dt for e in sample):
        raise ValueError("Fit one cadence at a time")
    scale = max(0.015, np.median([e.noise for e in sample]))
    fixed = template.integrated(t, dt)
    initial = np.clip(fixed @ y / (fixed @ fixed), 0.03, 8.0)

    def loss(p):
        return p[0] * template.integrated(t, dt, p[1] / (period * DAY), p[2]) - y

    p0 = [initial, 0.0, 1.0]
    res = least_squares(
        loss,
        p0,
        bounds=([0.001, -1080.0, 0.65], [12.0, 1080.0, 1.45]),
        x_scale=[initial, 60.0, 0.1],
        loss="soft_l1",
        f_scale=1.5 * scale,
        ftol=1.0e-10,
    )
    if not res.success:
        raise ValueError(res.message)
    p = res.x
    r = loss(p)
    # Use the derivative of the estimating equations, not the robust solver's
    # modified Jacobian. Each eclipse contributes a single correlated score.
    jac = []
    for j, step in enumerate([0.0001, 0.1, 0.00002]):
        delta = np.eye(3)[j] * step
        jac.append((loss(p + delta) - loss(p - delta)) / (2 * step))
    jmat = np.column_stack(jac)
    weights = 1 / np.sqrt(1 + (r / (1.5 * scale)) ** 2)
    normal = (jmat.T * weights**3) @ jmat
    influence = (np.linalg.pinv(normal) @ jmat.T) * (r * weights)
    sums = np.stack([np.bincount(group, weights=piece, minlength=n) for piece in influence])
    sigma = np.std(sums, axis=1, ddof=1) * np.sqrt(n)
    factor = template.fwhm() * period * 1440.0
    return dict(
        n=n,
        samples=len(y),
        depth=p[0],
        shift_s=p[1],
        stretch=p[2],
        depth_err=sigma[0],
        shift_err=sigma[1],
        stretch_err=sigma[2],
        fwhm_min=p[2] * factor,
        fwhm_err=sigma[2] * factor,
        area_fit_s=p[0] / 100 * p[2] * template.area() * period * DAY,
        rms_pct=np.sqrt(np.mean(r * r)),
        edge=bool(res.active_mask.any()),
    )


def analyze(v, base, ref, halves=False):
    sample = list(intervals(v, base))
    for phase in LA:
        events = [e for e in sample if e.cycle % 1 == phase]
        tag = dict(
            tic=v.tic, sector=v.sector, source=v.source, baseline=base, phase=phase, dt_s=v.dt * DAY
        )
        if len(events) < 3:
            yield dict(**tag, part="all", n=len(events), edge=True)
            continue
        cut = len(events) // 2
        parts = {"all": events}
        if halves:
            parts.update(first=events[:cut], last=events[cut:])
        for group, take in parts.items():
            if len(take) < 3:
                continue
            outcome = fit(take, ref[phase][0], v.period)
            yield dict(**tag, part=group, btjd=np.mean([e.t for e in take]), **outcome)


def run(out):
    models: list[dict] = []
    rows = []
    sectors = table("hi-depth-sectors", DERIVED)
    for tic in PRIMARY:
        ref = reference(tic, sectors)
        for phase, (template, depth) in ref.items():
            models.extend(
                dict(tic=tic, phase=phase, node=t, fraction=y, depth=depth)
                for t, y in zip(template.x, template.y, strict=True)
            )
        print(
            tic,
            [(k, round(depth, 3), round(temp.fwhm(), 6)) for k, (temp, depth) in ref.items()],
            flush=True,
        )
        for d in sectors[sectors.tic == tic].itertuples():
            for v in data(d):
                for base in BASES:
                    if v.source not in ["medium", "sap", "pdc"] and base != "local":
                        continue
                    rows.extend(analyze(v, base, ref, halves=v.source == "medium" and base == "local"))
    all_fits = pd.DataFrame(rows)
    selected = all_fits[
        (all_fits.source == "medium")
        & (all_fits.baseline == "local")
        & (all_fits.part == "all")
        & (all_fits.phase == 0)
    ]
    print(
        selected[["tic", "sector", "depth", "depth_err", "fwhm_min", "fwhm_err", "shift_s", "edge"]]
        .round(4)
        .to_string(index=False)
    )
    write_csv(pd.DataFrame(models), out / "hi-depth-template.csv")
    write_csv(all_fits, out / "hi-depth-fit.csv")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out", type=Path, default=RESULTS)
    run(p.parse_args().out)
