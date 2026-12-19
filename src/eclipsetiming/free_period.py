"""Search for long timing cycles using only the already measured TESS eclipse times."""

import argparse
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.optimize import minimize_scalar

from .core import DAY, DERIVED, PRIMARY, RESULTS, table, write_csv

# Coordinates for reporting fitted coefficients. No period or phase comes from another instrument.
PIVOT = 2800.0  # BTJD
BOUNDS = (1 / 3000, 1 / 100)
EXTENDED = (1 / 5000, 1 / 50)
GRID = np.linspace(*BOUNDS, 12001)


def sample(events, tic, shallow=False):
    cut = (events.tic == tic) & (events.cycle % 1 == (0.5 if shallow else 0))
    q = events[cut].sort_values("cycle")
    if len(q) < 2 or q.cycle.duplicated().any():
        raise ValueError("Expected distinct eclipse cycles")
    # Remove the measured delay from each date before recovering the linear cycle grid.
    nominal = q.btjd.to_numpy() - q.offset_s.to_numpy() / DAY
    cycle = q.cycle.to_numpy()
    tick = np.polyval(np.polyfit(cycle, nominal, 1), cycle)
    if not np.allclose(tick, nominal, rtol=0, atol=1e-7) or np.any(np.diff(tick) <= 0):
        raise ValueError("Inconsistent short clock")
    return pd.DataFrame(
        dict(
            sector=q.sector.to_numpy(),
            season=np.cumsum(np.diff(tick, prepend=tick[0]) > 85),
            t=tick - PIVOT,
            y=q.offset_s.to_numpy(),
        )
    )


def weights(d, equal_events=False):
    w = np.ones(len(d)) if equal_events else 1 / d.groupby("sector").t.transform("size").to_numpy()
    return w / w.sum()


def line(t):
    return np.column_stack((np.ones_like(t), t / 1000))


def wave(t, frequency):
    a = (2 * np.pi * frequency) * t
    return np.column_stack((line(t), np.cos(a), np.sin(a)))


def fit(x, y, w):
    root = np.sqrt(w)
    beta, _, rank, _ = np.linalg.lstsq(x * root[:, None], y * root, rcond=None)
    if rank != x.shape[1]:
        raise ValueError("Underdetermined clock")
    return beta, float(np.sqrt(w @ (y - x @ beta) ** 2))


class Scan:
    """Weighted projections onto the part of each sine/cosine orthogonal to the short clock."""

    def __init__(self, t, w, frequencies, *, phase=None):
        self.frequency = frequencies
        root = np.sqrt(w)
        q = np.linalg.qr(line(t) * root[:, None])[0]
        self.short = q * root[:, None]
        if phase is None:
            phase = (2 * np.pi * frequencies[:, None]) * t
        a = np.cos(phase) * root
        b = np.sin(phase) * root
        a -= (a @ q) @ q.T
        b -= (b @ q) @ q.T
        a /= np.linalg.norm(a, axis=1, keepdims=True)
        b -= np.sum(a * b, axis=1, keepdims=True) * a
        b /= np.linalg.norm(b, axis=1, keepdims=True)
        self.cos = a * root
        self.sin = b * root
        self.w = w

    def baseline(self, y):
        return self.w @ (y**2) - np.sum((self.short.T @ y) ** 2, axis=0)

    def gain(self, y):
        return (self.cos @ y) ** 2 + (self.sin @ y) ** 2

    def trials(self, simulations):
        """Search columns in batches to bound memory use on large injection grids."""
        out = []
        for low in range(0, simulations.shape[1], 128):
            y = simulations[:, low : low + 128]
            gain = self.gain(y)
            j = np.argmax(gain, axis=0)
            out.append(np.column_stack((1 / self.frequency[j], gain.max(axis=0), self.baseline(y))))
        return np.vstack(out).T


def minima(cost):
    middle = np.flatnonzero((cost[1:-1] < cost[:-2]) & (cost[1:-1] <= cost[2:])) + 1
    return np.r_[0, middle, len(cost) - 1]


def search(d, frequencies=GRID, equal_events=False):
    t, y = d.t.to_numpy(), d.y.to_numpy()
    w = weights(d, equal_events)
    scan = Scan(t, w, frequencies)
    curve = np.sqrt(np.maximum(0, scan.baseline(y) - scan.gain(y)))
    _, short = fit(line(t), y, w)
    _, drift = fit(np.column_stack((line(t), (t / 1000) ** 2)), y, w)
    peaks = []
    for j in minima(curve):
        f = frequencies[j]
        edge = j in (0, len(frequencies) - 1)
        if not edge:
            step = frequencies[j + 1] - f
            opt = minimize_scalar(
                lambda z, center=f, width=step: fit(wave(t, center + width * z), y, w)[1],
                bounds=(-1, 1),
                method="bounded",
                options={"xatol": 1e-9},
            )
            if not opt.success:
                raise ValueError(opt.message)
            f += opt.x * step
        b, rms = fit(wave(t, f), y, w)
        peaks.append(
            dict(
                period_d=1 / f,
                rms_s=rms,
                linear_s=short,
                drift_s=drift,
                amplitude_s=np.hypot(*b[2:]),
                intercept_s=b[0],
                trend_s_per_kd=b[1],
                cos_s=b[2],
                sin_s=b[3],
                endpoint=edge,
            )
        )
    peaks.sort(key=lambda r: r["rms_s"])
    return peaks, curve


def predict(training, test, period, orbit_basis=None):
    w = weights(training)
    t, y = training.t.to_numpy(), training.y.to_numpy()
    u = test.t.to_numpy()
    orbit_basis = orbit_basis or (lambda times: wave(times, 1 / period))
    designs = {
        "linear": line,
        "drift": lambda v: np.column_stack((line(v), (v / 1000) ** 2)),
        "periodic": orbit_basis,
    }
    errors = test[["sector", "season"]].copy()
    for name, basis in designs.items():
        coeff = fit(basis(t), y, w)[0]
        errors[name + "_s"] = test.y.to_numpy() - basis(u) @ coeff
    return errors.groupby(["season", "sector"], as_index=False).median().assign(period_d=period)


def run(out):
    events = table("events", DERIVED)
    records, curves, scores = [], [], []
    for tic in PRIMARY:
        deep = sample(events, tic)
        med = deep.groupby("sector", as_index=False).median()
        variants = {
            "deep": deep,
            "shallow": sample(events, tic, True),
            "median": med,
            "event": deep,
            "extended": deep,
        }
        for s in deep.season.unique():
            variants[f"omit-{s}"] = deep[deep.season != s]
        for name, d in variants.items():
            axis = np.linspace(*EXTENDED, 24001) if name == "extended" else GRID
            peaks, curve = search(d, axis, name == "event")
            for rank, row in enumerate(peaks, 1):
                records.append(
                    dict(tic=tic, sample=name, rank=rank, n=len(d), sectors=d.sector.nunique(), **row)
                )
            if name in ("deep", "shallow"):
                curves.append(
                    pd.DataFrame(dict(tic=tic, sample=name, period_d=1 / axis[::5], rms_s=curve[::5]))
                )
            if name.startswith("omit-"):
                held = deep.loc[~deep.index.isin(d.index)]
                scores.append(predict(d, held, peaks[0]["period_d"]).assign(tic=tic))
    results = pd.DataFrame(records)
    heldout = pd.concat(scores, ignore_index=True)
    write_csv(results, out / "free-period-peaks.csv")
    write_csv(pd.concat(curves, ignore_index=True), out / "free-period-scan.csv")
    write_csv(heldout, out / "free-period-held.csv")
    print(
        results.loc[
            results["rank"] == 1,
            ["tic", "sample", "n", "sectors", "period_d", "rms_s", "linear_s", "drift_s", "amplitude_s"],
        ]
        .round(2)
        .to_string(index=False)
    )
    print(heldout.round(2).to_string(index=False))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=RESULTS)
    run(parser.parse_args().out)
