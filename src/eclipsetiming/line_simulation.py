"""Check line-width leakage in translations and blends sampled like the Gaia data."""

import argparse
from pathlib import Path

import numpy as np
import pandas as pd

from . import lines
from .core import DERIVED, PRIMARY, RESULTS, table, targets, write_csv
from .line_power import coefficients, gaussian, grid, indicators, negative_power, physics
from .line_width import best_ratio
from .orbit import solve
from .spectra import CA, Spectra, clock

DRAWS = 64


def translated(sp):
    """Apply the archive velocities to one fixed empirical template per line."""
    f = np.ones_like(sp.flux)
    for w in CA:
        keep, v, _, _ = grid(w, 310)
        use, ext, _, _ = grid(w, 540)
        rows = []
        for y, rv in zip(sp.flux[:, use], sp.v, strict=True):
            ok = np.isfinite(y)
            rows.append(np.interp(ext + rv, ext[ok], y[ok]))
        source = np.median(rows, axis=0)
        f[:, keep] = np.stack([np.interp(v - rv, ext, source) for rv in sp.v])
    return f


def sampled(tic, sp, phase, v, folder, kind):
    if kind == "empirical":
        return translated(sp)
    common = kind == "single"
    specs = table("spectral-models", folder)
    name = "co" if common else "at_timing_scale"
    obj = specs[(specs.tic == tic) & (specs.family == "calcium") & (specs.model == name)].iloc[0]
    variant = "co" if common else "slow"
    s = lines.prepare(sp, phase, v)
    p = np.array([obj[k] for k in lines.MODELS[variant]])
    b = lines.nuisance(lines.templates(p, s, variant)[0], s)
    sign = -1.0 if kind == "reversed" else 1.0
    c1 = obj.gamma + obj.K1 * s.u + sign * obj.A * v
    c2 = c1 if common else obj.gamma + sign * obj.B * v
    output = np.ones_like(sp.flux)
    for row, w in zip(b, CA, strict=True):
        ix, x, _, _ = grid(w, 310)
        a = np.exp(-0.5 * ((x[None, :] - c1[:, None]) / obj.s1) ** 2)
        h = np.exp(-0.5 * ((x[None, :] - c2[:, None]) / obj.s2) ** 2)
        output[:, ix] = 1 - (row[0] + row[1] * x / 225 + row[2] * a + row[3] * h)
    return output


def measure(y, x, r):
    p = solve(x, y)
    shape = x[:, 1] + 2 * r * x[:, -1] + r * r * x[:, 2]
    simple = np.column_stack([x[:, 0], shape])
    z = solve(simple, y)
    return p[-1], z[1]


def run(tic, folder, draws=DRAWS):
    sp = Spectra.load(tic)
    o = targets().loc[tic]
    phase, v, _ = clock(o, sp.t, table("events", DERIVED))
    u = -np.sin(phase)
    line, D = physics(tic, folder)
    r = D / line.K1
    x = indicators(u, v)
    take = np.isfinite(sp.flux)
    errors = np.where(np.isfinite(sp.noise), sp.noise, np.nanmedian(sp.noise, axis=1)[:, None])
    if not np.all(errors > 0):
        raise ValueError("Invalid spectral uncertainty")
    output = []
    for kind in ("observed", "single", "empirical", "timing", "reversed"):
        rng = np.random.default_rng(tic)
        template = None if kind == "observed" else sampled(tic, sp, phase, v, folder, kind)
        for draw in range(-1, draws if template is not None else 0):
            if template is None:
                y = sp.flux
            else:
                y = np.where(
                    take, template + (0 if draw < 0 else rng.normal(size=errors.shape) * errors), np.nan
                )
            _, sig = gaussian(y, 300)
            row = dict(
                tic=tic,
                model=kind,
                draw=draw,
                limits=sum((sig < 15.01) | (sig > 169.99)),
                ratio=best_ratio(sig * sig, u, v),
            )
            a = negative_power(coefficients(y, 300, 1), (1, 2))
            b = negative_power(coefficients(y, 300, 2), (1, 2))
            for name, z in (("width2", sig * sig), ("p1", a), ("p2", b)):
                cross, slope = measure(z, x, r)
                row[name + "_cross"] = cross
                row[name + "_slope"] = slope
            output.append(row)
        print(tic, kind, flush=True)
    return pd.DataFrame(output)


def analyze(folder):
    d = pd.concat([run(tic, folder) for tic in PRIMARY], ignore_index=True)
    results = []
    for tic, a in d.groupby("tic"):
        real = a[a.model == "observed"].iloc[0]
        for name, b in a[a.model != "observed"].groupby("model"):
            simulated = b[b.draw >= 0]
            for field in ("width2_cross", "p1_cross", "p2_cross", "width2_slope", "ratio"):
                z = simulated[field].to_numpy()
                measured = real[field]
                results.append(
                    dict(
                        tic=tic,
                        model=name,
                        quantity=field,
                        observed=measured,
                        noiseless=b[b.draw < 0][field].item(),
                        draws=len(z),
                        median=np.median(z),
                        q05=np.quantile(z, 0.05),
                        q95=np.quantile(z, 0.95),
                        aligned=sum(np.sign(z) == np.sign(measured)),
                        as_large_aligned=sum(z * measured >= measured**2),
                        trials_limited=sum(simulated.limits > 0),
                    )
                )
    comparison = pd.DataFrame(results)
    print(comparison[comparison.quantity == "width2_cross"].round(2).to_string(index=False))
    write_csv(d, folder / "line-simulations.csv")
    write_csv(comparison, folder / "line-simulation-check.csv")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=RESULTS)
    analyze(parser.parse_args().out)
