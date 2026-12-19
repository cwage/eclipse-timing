"""Test whether the migrating bright band behaves like one persistent sine wave."""

import argparse
from dataclasses import dataclass
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.optimize import minimize_scalar

from .core import RESULTS, table, targets, write_csv
from .hi_fetch import TIC
from .hi_wave import harmonics, robust, sources
from .hi_wave_dates import K2_PEAKS
from .orbit import rms, solve

GRID = np.linspace(-0.08, 0.08, 161)
TAU = 2 * np.pi


@dataclass
class Curve:
    turn: np.ndarray
    level: np.ndarray
    start: float
    span: float

    def part(self, ok):
        return Curve(self.turn[ok], self.level[ok], self.start, self.span)

    @property
    def time(self):
        return (self.turn - self.start) / self.span - 0.5

    def trends(self):
        return np.column_stack(
            [np.ones(len(self.time)), self.time, pair(2 * self.turn), pair(3 * self.turn)]
        )

    def fundamental(self, delta, dual=False):
        mid = self.time * self.span
        wave = pair(self.turn + mid * delta)
        if not dual:
            return wave
        # The smooth limit of the second wave as the frequencies coalesce.
        carrier = pair(self.turn)
        if abs(delta) < 1e-9:
            return np.column_stack(
                [carrier, self.time[:, None] * np.column_stack([-carrier[:, 1], carrier[:, 0]])]
            )
        return np.column_stack([carrier, (wave - carrier) / (TAU * delta * self.span)])


def pair(q):
    return np.column_stack([np.cos(TAU * q), np.sin(TAU * q)])


def clean(o, source, width=0.065, remove=True):
    method, t, f, _, _, _ = source
    turn = (t - o.epoch_btjd) / o.inner_days
    keep = abs(turn - 0.5 * np.rint(2 * turn)) > width
    if remove:
        if method in ("sap", "roll"):
            events = table("hi-flash-clock", RESULTS)
            at = events[events.cadence.isin(K2_PEAKS)].btjd.unique()
        else:
            events = table("hi-flash-tess-events", RESULTS)
            at = events[events.sector == int(method[1:])].btjd.unique()
        for point in at:
            keep &= (t < point - 1 / 24) | (t > point + 4 / 24)
    return Curve(turn[keep], 100 * (f[keep] / np.median(f) - 1), turn.min(), np.ptp(turn))


def cycles(o, m, c):
    rows = []
    for j in np.unique(np.rint(c.turn)):
        mask = abs(c.turn - j) < 0.5
        d = (c.turn - j)[mask]
        if len(d) < 24 or np.ptp(d) < 0.72 or (d > 0).sum() < 9 or (d < 0).sum() < 9:
            continue
        h = harmonics(d, 3)
        cond = np.linalg.cond(h)
        if cond > 8:
            continue
        b = robust(h, c.level[mask])
        resid = c.level[mask] - h @ b
        row = dict(
            method=m,
            cycle=j,
            btjd=o.epoch_btjd + j * o.inner_days,
            points=mask.sum(),
            condition=cond,
            mean_pct=b[0],
            mad_pct=1.4826 * np.median(abs(resid - np.median(resid))),
        )
        for k in (1, 2, 3):
            cos, sin = b[k], b[k + 3]
            row.update(
                {
                    f"cos{k}": cos,
                    f"sin{k}": sin,
                    f"amp{k}": np.hypot(cos, sin),
                    f"phase{k}": np.arctan2(sin, cos) / TAU,
                }
            )
        rows.append(row)
    df = pd.DataFrame(rows)
    df["unwrapped"] = np.unwrap(df.phase1.to_numpy() * TAU) / TAU
    df["hours"] = df.unwrapped * 24 * o.inner_days
    return df


def design(c, offset, dual):
    return np.column_stack([c.trends(), c.fundamental(offset, dual)])


def frequency(c, dual=False):
    """Profile linear nuisance parameters exactly. Include a grid of trial frequencies."""
    other = c.trends()
    if dual:
        other = np.column_stack([other, pair(c.turn)])
    proj = np.linalg.qr(other, mode="reduced")[0]
    residual = c.level - proj @ (proj.T @ c.level)

    def cost(offset):
        z = c.fundamental(offset, dual)[:, -2:]
        z = z - proj @ (proj.T @ z)
        cross = z.T @ residual
        return max(0, (residual @ residual - cross @ np.linalg.solve(z.T @ z, cross)) / len(residual))

    values = np.array([cost(v) for v in GRID])
    i = int(np.argmin(values))
    fit = minimize_scalar(
        cost,
        bounds=(GRID[max(0, i - 1)], GRID[min(len(GRID) - 1, i + 1)]),
        method="bounded",
        options={"xatol": 2e-10},
    )
    return float(fit.x), np.sqrt(values)


def estimate(c, offset, dual=False):
    z = design(c, offset, dual)
    b = solve(z, c.level)
    diff = c.level - z @ b
    amp = float(np.linalg.norm(b[-2:]))
    locked = 0.0
    if dual:
        if abs(offset) > 1e-9:
            v = b[-2:] / (TAU * c.span * offset)
            amp = float(np.linalg.norm(v))
            locked = float(np.linalg.norm(b[-4:-2] - v))
        else:
            amp = locked = np.nan
    return b, dict(
        amplitude_pct=amp,
        orbital_amp_pct=locked,
        rms_pct=rms(diff),
        n=len(diff),
        condition=np.linalg.cond(z),
    )


def assessment(c, test, offset, dual=False):
    """Only the nuisance terms are fitted to the test data."""
    b, info = estimate(c, offset, dual)
    u = test.trends()
    pred = test.fundamental(offset, dual) @ b[u.shape[1] :]
    signal = test.level - u @ solve(u, test.level)
    residual = signal - (pred - u @ solve(u, pred))
    return dict(**info, held_count=len(signal), held_0_pct=rms(signal), held_pct=rms(residual))


def summarize(o, m, c, transfer, which, run_grid):
    start = c.start
    rows = []
    profiles = []
    mid = c.time
    sections = {"full": np.ones(len(mid), dtype=bool)}
    if which == "base":
        sections.update(first=mid < 0, second=mid >= 0, trim_start=mid > -0.4, trim_end=mid < 0.4)
    for label, mask in sections.items():
        half = c.part(mask)
        delta, grid = frequency(half)
        models: list[tuple[str, float, bool]] = [("locked", 0.0, False), ("free", delta, False)]
        if m == "sap" and which == "base" and label == "full":
            transfer["k2"] = delta
        if label == "full":
            models.append(("k2", transfer["k2"], False))
        if which == "base":
            second, dual_grid = frequency(half, True)
            models.extend([("linear", 0.0, True), ("two", second, True)])
            if run_grid:
                profiles.append(
                    pd.DataFrame(dict(method=m, section=label, offset=GRID, free=grid, two=dual_grid))
                )
        for name, offset, dual in models:
            period = o.inner_days / (1 + offset)
            tag = dict(
                method=m,
                series=which,
                section=label,
                model=name,
                offset=offset,
                period_h=period * 24,
                minutes_from_orbit=(period - o.inner_days) * 1440,
                relative_turns=offset * np.ptp(half.turn),
                start_day=(half.turn.min() - start) * o.inner_days,
                days=np.ptp(half.turn) * o.inner_days,
                boundary=abs(offset) > 0.07999,
            )
            if label in ("first", "second"):
                r = assessment(half, c.part(~mask), offset, dual)
            else:
                _, r = estimate(half, offset, dual)
            rows.append(dict(**tag, **r))
    return rows, profiles


def injection(o, c, m):
    """Retain the residuals to the two-frequency fit and put one known signal back."""
    delta, _ = frequency(c, True)
    z = design(c, delta, True)
    b = solve(z, c.level)
    residual = c.level - z @ b
    h = c.trends()
    base = h @ b[: h.shape[1]]
    for added in (0.0, 0.005):
        v = c.fundamental(added)
        for phase in np.arange(4) / 4:
            amp = 2.0
            wave = amp * v @ pair(np.array([phase]))[0]
            sim = Curve(c.turn, base + wave + residual, c.start, c.span)
            estimated, _ = frequency(sim)
            yield dict(
                method=m,
                phase=phase,
                injected=added,
                semi_amplitude_pct=amp,
                offset=estimated,
                error_min=1440 * o.inner_days * (1 / (1 + estimated) - 1 / (1 + added)),
                resid_pct=rms(residual),
            )


def run(folder):
    o = targets().loc[TIC]
    details = []
    transfer: dict[str, float] = {}
    records = []
    grid = []
    tests = []
    for source in sources(o):
        m = source[0]
        for name, width, remove in [
            ("base", 0.065, True),
            ("all_peaks", 0.065, False),
            ("narrow", 0.05, True),
            ("wide", 0.08, True),
        ]:
            c = clean(o, source, width, remove)
            r, profiles = summarize(o, m, c, transfer, name, True)
            records.extend(r)
            grid.extend(profiles)
            if name == "base":
                details.append(cycles(o, m, c))
                tests.extend(injection(o, c, m))
    rows = pd.DataFrame(records)
    report = rows[(rows.series == "base") & (rows.section == "full") & (rows["method"] != "roll")]
    print(
        report[
            [
                "method",
                "model",
                "period_h",
                "minutes_from_orbit",
                "relative_turns",
                "amplitude_pct",
                "orbital_amp_pct",
                "rms_pct",
            ]
        ]
        .round(4)
        .to_string(index=False)
    )
    for name, d in [
        ("fits", rows),
        ("cycles", pd.concat(details, ignore_index=True)),
        ("scan", pd.concat(grid, ignore_index=True)),
        ("injection", pd.DataFrame(tests)),
    ]:
        write_csv(d, folder / f"hi-drift-{name}.csv")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out", type=Path, default=RESULTS)
    run(p.parse_args().out)
