"""Allow eccentric orbits in the timing-only search. No external orbit is supplied."""

import argparse
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.optimize import least_squares, minimize

from .core import DERIVED, PRIMARY, RESULTS, table, write_csv
from .free_period import BOUNDS, GRID, fit, line, minima, predict, sample, weights
from .orbit import kepler

MAX_E = 0.7
TAU = 2 * np.pi


def ellipse(t, f, e, phase):
    # Constant -e and sqrt(1-e**2) factors are absorbed by the intercept and amplitudes.
    u = kepler(TAU * f * t + phase, e)
    return np.column_stack((line(t), np.cos(u), np.sin(u)))


class Scores:
    """Eliminate a line and two projected amplitudes for all omitted seasons at once."""

    def __init__(self, d):
        t = d.t.to_numpy()[:, None]
        s = d.season.to_numpy()
        self.omit = np.r_[-1, np.unique(s)]
        w = weights(d)[:, None] * (s[:, None] != self.omit)
        w /= w.sum(axis=0)
        z = t - (w * t).sum(axis=0)
        z /= np.sqrt((w * z**2).sum(axis=0))
        y = d.y.to_numpy()[:, None]
        y = y - (w * y).sum(axis=0) - z * (w * z * y).sum(axis=0)
        self.sq = (w * y**2).sum(axis=0)
        self.w = w
        self.proj = np.hstack((w, w * z, w * y))

    def cost(self, u):
        c, s = np.cos(u), np.sin(u)
        c0, c1, cy = np.hsplit(c @ self.proj, 3)
        s0, s1, sy = np.hsplit(s @ self.proj, 3)
        cc = (c * c) @ self.w - c0**2 - c1**2
        ss = (s * s) @ self.w - s0**2 - s1**2
        cs = (c * s) @ self.w - c0 * s0 - c1 * s1
        det = cc * ss - cs**2
        if np.any(det <= 0):
            raise ValueError("Degenerate orbital projection")
        return self.sq - (ss * cy**2 + cc * sy**2 - 2 * cs * cy * sy) / det


def coarse(d, freq, es, nphase):
    scores = Scores(d)
    t = d.t.to_numpy()
    e = np.r_[0.0, np.repeat(es, nphase)]
    phi = np.r_[0.0, np.tile(np.arange(nphase) * (TAU / nphase), len(es))]
    cost = np.empty((len(freq), len(e), len(scores.omit)))
    for start in range(0, len(freq), 6):
        f = freq[start : start + 6]
        m = (TAU * f[:, None, None]) * t + phi[None, :, None]
        u = kepler(m, e[None, :, None])
        cost[start : start + len(f)] = scores.cost(u.reshape(-1, len(t))).reshape(len(f), len(e), -1)
    return cost, e, phi, scores.omit


def evaluate(params, t):
    f, e, phase, x0, x1, a, b = params
    k = t / 1000
    u = kepler(TAU * f * k + phase, e)
    c, s = np.cos(u), np.sin(u)
    model = x0 + x1 * k + a * c + b * s
    g = (b * c - a * s) / (1 - e * c)
    jac = np.column_stack((TAU * k * g, s * g, g, np.ones(len(t)), k, c, s))
    return model, jac


def refine(d, f, e, phase, max_e=MAX_E):
    t, y, w = d.t.to_numpy(), d.y.to_numpy(), weights(d)
    root = np.sqrt(w)
    initial = fit(ellipse(t, f, e, phase), y, w)[0]
    x0 = np.r_[1000 * f, e, phase, initial]
    res = least_squares(
        lambda x: (evaluate(x, t)[0] - y) * root,
        x0,
        jac=lambda x: evaluate(x, t)[1] * root[:, None],
        bounds=([1000 * BOUNDS[0], 0.0, *([-np.inf] * 5)], [1000 * BOUNDS[1], max_e, *([np.inf] * 5)]),
        ftol=1e-11,
        gtol=1e-10,
        xtol=1e-11,
        x_scale="jac",
        max_nfev=600,
    )
    # The phase and the amplitudes become redundant for nearly circular orbits.
    # In slow valleys optimize only three parameters, projecting the linear ones out.
    if not res.success:

        def projected(p):
            coefs = fit(ellipse(t, p[0] / 1000, p[1], p[2]), y, w)[0]
            model, jac = evaluate(np.r_[p, coefs], t)
            delta = model - y
            return w @ delta**2, 2 * (delta * w) @ jac[:, :3]

        res = minimize(
            projected,
            res.x[:3],
            jac=True,
            method="L-BFGS-B",
            bounds=((1000 * BOUNDS[0], 1000 * BOUNDS[1]), (0, max_e), (None, None)),
            options={"ftol": 1e-12, "maxiter": 2000, "maxls": 50},
        )
        if not res.success:
            return None
    freq, e, angle = res.x[:3]
    phase = angle % TAU
    b, rms = fit(ellipse(t, freq / 1000, e, phase), y, w)
    edge = min(freq / 1000 - BOUNDS[0], BOUNDS[1] - freq / 1000) < 1e-9
    return dict(
        period_d=1000 / freq,
        rms_s=rms,
        ecc=e,
        phase_rad=phase,
        intercept_s=b[0],
        trend_s_per_kd=b[1],
        cos_s=b[2],
        sin_s=b[3],
        amplitude_s=np.hypot(b[2], b[3]),
        edge=edge,
        high_e=e > max_e - 1e-5,
    )


def seeds(cost, e):
    # Cover distinct frequency minima on the envelope, then start the best few
    # from several eccentricities so that a flat, nearly circular seed cannot dominate.
    envelope = cost.min(axis=1)
    candidates = minima(envelope)
    ordered = candidates[np.argsort(envelope[candidates], kind="stable")]
    for rank, j in enumerate(ordered[:24]):
        yield j, np.argmin(cost[j])
        if rank < 5:
            for shape in (e == 0, (e > 0) & (e < 0.4), e >= 0.4):
                if not shape.any():
                    continue
                k = np.argmin(np.where(shape, cost[j], np.inf))
                if k != np.argmin(cost[j]):
                    yield j, k


def optimize_seeds(train, freq, cost, e, phase, max_e):
    solutions = []
    n_failed = 0
    for j, k in seeds(cost, e):
        r = refine(train, freq[j], e[k], phase[k], max_e)
        if r is None:
            n_failed += 1
        else:
            solutions.append(r)
    solutions.sort(key=lambda r: r["rms_s"])
    keep: list[dict] = []
    for r in solutions:
        if all(abs(r["period_d"] / p["period_d"] - 1) > 1e-4 for p in keep):
            keep.append(r)
    if not keep or keep[0]["rms_s"] ** 2 > cost.min() + 1e-4:
        raise RuntimeError("Failed to refine the best orbital solution")
    return keep, n_failed


def solve_grid(d, freq, es, nphase, max_e=MAX_E):
    if max(es) > max_e:
        raise ValueError("Seed eccentricities exceed the bound")
    bank, e, phase, removals = coarse(d, freq, es, nphase)
    for i, omit in enumerate(removals):
        train = d[d.season != omit]
        keep, n_failed = optimize_seeds(train, freq, bank[:, :, i], e, phase, max_e)
        yield omit, keep, n_failed


def run(out):
    events = table("events", DERIVED)
    all_fits, testing = [], []
    for tic in PRIMARY:
        d = sample(events, tic)
        for omit, peaks, n_failed in solve_grid(
            d, GRID[::10], np.array([0.15, 0.30, 0.45, 0.60, MAX_E]), 20
        ):
            for rank, p in enumerate(peaks, 1):
                all_fits.append(dict(tic=tic, omit=omit, rank=rank, failed_seeds=n_failed, **p))
            print(
                tic,
                omit,
                " ".join(
                    f"{p['period_d']:.2f} d e={p['ecc']:.2f} RMS={p['rms_s']:.2f} s" for p in peaks[:2]
                ),
                "failed",
                n_failed,
                flush=True,
            )
            if omit >= 0:
                best = peaks[0]

                def basis(t, r=best):
                    return ellipse(t, 1 / r["period_d"], r["ecc"], r["phase_rad"])

                errors = predict(d[d.season != omit], d[d.season == omit], best["period_d"], basis)
                testing.append(errors.assign(tic=tic))
    write_csv(pd.DataFrame(all_fits), out / "free-period-ellipses.csv")
    write_csv(pd.concat(testing, ignore_index=True), out / "free-period-ellipse-held.csv")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=RESULTS)
    run(parser.parse_args().out)
