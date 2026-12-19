"""Test spectral broadening without fitting a velocity to the combined lines."""

import argparse
from itertools import combinations
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.optimize import least_squares

from .core import DERIVED, PRIMARY, RESULTS, C, table, targets, write_csv
from .orbit import solve
from .spectra import CA, WAVE, Spectra, clock
from .spectral_tests import blocks

WINDOWS = (300, 225, 375)


def grid(rest, window):
    """Native samples with pixel intervals clipped at the integration boundary."""
    v = C * (WAVE / rest - 1)
    h = np.median(np.diff(v)) / 2
    valid = abs(v) < window + h
    a = np.maximum(v[valid] - h, -window)
    b = np.minimum(v[valid] + h, window)
    return valid, v[valid], a, b


def coefficients(flux, window, harmonic):
    # A constant continuum integrates to zero over the complete interval.
    k = np.pi * harmonic / window
    output = []
    for wavelength in CA:
        valid, _, a, b = grid(wavelength, window)
        delta = np.exp(-1j * k * (a + b) / 2) * (b - a) * np.sinc(k * (b - a) / (2 * np.pi))
        output.append((1 - flux[:, valid]) @ delta)
    return np.column_stack(output)


def negative_power(c, indices=(0, 1, 2)):
    """An increase indicates a loss of power common to different lines."""
    return -np.mean([np.real(c[:, i] * np.conj(c[:, j])) for i, j in combinations(indices, 2)], axis=0)


def gaussian(flux, window, indices=(0, 1, 2), velocities=None):
    """Fit line widths separately for each epoch, sharing shape across the three lines."""
    data = []
    for j in indices:
        wavelength = CA[j]
        valid, v, _, _ = grid(
            wavelength, window if velocities is None else window + np.max(abs(velocities)) + 10
        )
        data.append((v, 1 - flux[:, valid]))
    widths = []
    centers = []
    for index in range(len(flux)):
        measured = []
        for v, y in data:
            ok = np.isfinite(y[index])
            if velocities is not None:
                ok &= abs(v - velocities[index]) < window
            measured.append((v[ok], y[index, ok]))

        def residual(p, measured=measured):
            mu, sig = p
            pieces = []
            for t, y in measured:
                x = np.column_stack([np.ones_like(t), t / window, np.exp(-0.5 * ((t - mu) / sig) ** 2)])
                pieces.append(y - x @ solve(x, y))
            return np.concatenate(pieces)

        start = 0 if velocities is None else velocities[index]
        result = least_squares(residual, [start, 62], bounds=([-145, 15], [145, 170]))
        if not result.success:
            raise ArithmeticError(result.message)
        centers.append(result.x[0])
        widths.append(result.x[1])
    return np.array(centers), np.array(widths)


def indicators(u, v, slope=False):
    x = np.column_stack([np.ones(len(u)), u * u, v * v])
    if slope:
        x = np.column_stack([x, u, v])
    return np.column_stack([x, u * v])


def compare(y, x, g):
    """Blocked validation of the cross term, conditional on the two squared terms."""
    full = solve(x, y)
    gains = []
    sse = []
    estimates = []
    for group in np.unique(g):
        test = g == group
        b = solve(x[~test], y[~test])
        b0 = solve(x[~test, :-1], y[~test])
        e0 = y[test] - x[test, :-1] @ b0
        e = y[test] - x[test] @ b
        gains.append(e0 @ e0 - e @ e)
        sse.append(e0 @ e0)
        estimates.append(b[-1])
    return dict(
        n=len(y),
        groups=len(gains),
        u2=full[1],
        v2=full[2],
        cross=full[-1],
        ratio=full[-1] / (2 * full[1]),
        cross_min=min(estimates),
        cross_max=max(estimates),
        gain_pct=100 * sum(gains) / sum(sse),
        improved=sum(np.array(gains) > 0),
    )


def fixed(y, u, v, g, k, K, D):
    out = []
    for name, d in [("short", 0.0), ("timing", D), ("reversed", -D)]:
        # A pure shift cancels from a cross product. Two fixed shapes give a cosine.
        z = -np.cos(k * (K * u + d * v))
        loss = []
        weights = []
        for group in np.unique(g):
            test = g == group
            h = z - z[~test].mean()
            r = y - y[~test].mean()
            w = max(0.0, h[~test] @ r[~test] / (h[~test] @ h[~test]))
            weights.append(w)
            e = r[test] - w * h[test]
            loss.append(e @ e)
        if name == "short":
            reference = np.array(loss)
        delta = reference - loss
        out.append(
            dict(
                model=name,
                n=len(g),
                K=K,
                D=d,
                gain_pct=100 * delta.sum() / reference.sum(),
                improved=sum(delta > 0),
                positive_scales=sum(np.array(weights) > 0),
            )
        )
    return out


def physics(tic, folder):
    m = table("spectral-models", folder)
    a = m[(m.tic == tic) & (m.family == "calcium") & (m.model == "at_timing_scale")].iloc[0]
    mm = table("mass-examples", folder)
    B = (
        mm[(mm.tic == tic) & (mm.assumed_pair_solar == 2) & (mm.direction == "same")]
        .iloc[0]
        .fraction_mass
    )
    return a, a.A / B


def experiment(tic, folder):
    o = targets().loc[tic]
    sp = Spectra.load(tic)
    phase, v, A = clock(o, sp.t, table("events", DERIVED))
    g = blocks(sp.t)
    u = -np.sin(phase)
    outside = abs(phase / np.pi - np.rint(phase / np.pi)) > 6 * o.sigma_phase
    line, D = physics(tic, folder)
    if not np.isclose(line.A, A):
        raise ValueError("Unmatched timing scale")
    base = pd.DataFrame(
        dict(
            tic=tic,
            transit_id=sp.transit,
            btjd=sp.t,
            group=g,
            u=u,
            v=v,
            timing_alpha=A,
            predicted_separation=line.K1 * u + D * v,
            outside=outside,
        )
    )
    metrics = []
    transfers: list[dict] = []
    measurements = []
    for window in WINDOWS:
        center, width = gaussian(sp.flux, window)
        values = {"width2": width**2}
        for h in (1, 2):
            c = coefficients(sp.flux, window, h)
            for suffix, which in (
                ("all", (0, 1, 2)),
                ("strong", (1, 2)),
                ("first_second", (0, 1)),
                ("first_third", (0, 2)),
            ):
                values[f"p{h}_{suffix}"] = negative_power(c, which)
        measurements.append(base.assign(window=window, center=center, width=width, **values))
        for method, z in values.items():
            ok = np.isfinite(z)
            row = dict(tic=tic, window=window, method=method)
            for name, take in (("all", ok), ("plus_linear", ok), ("outside", ok & outside)):
                x = indicators(u[take], v[take], name == "plus_linear")
                metrics.append(dict(**row, sample=name, **compare(z[take], x, g[take])))
            if method != "width2":
                k = int(method[1]) * np.pi / window
                transfer = fixed(z[ok], u[ok], v[ok], g[ok], k, line.K1, D)
                transfers.extend(dict(**row, **r) for r in transfer)
    return pd.concat(measurements), pd.DataFrame(metrics), pd.DataFrame(transfers)


def analyze(folder):
    a, b, c = zip(*[experiment(tic, folder) for tic in PRIMARY], strict=True)
    records = pd.concat(a)
    estimates = pd.concat(b)
    predictions = pd.concat(c)
    for frame, name in [
        (records, "line-powers"),
        (estimates, "line-width"),
        (predictions, "line-width-fixed"),
    ]:
        write_csv(frame, folder / f"{name}.csv")
    d = estimates.query("sample=='all' and method in ['width2','p1_all','p1_strong','p2_all']")
    print(d.drop(columns=["sample", "groups"]).round(3).to_string(index=False))
    print(
        predictions.query("window==300 and method in ['p1_all','p1_strong']")
        .round(3)
        .to_string(index=False)
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=RESULTS)
    analyze(parser.parse_args().out)
