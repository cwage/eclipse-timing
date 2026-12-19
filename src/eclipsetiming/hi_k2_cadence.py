"""Pass the measured TESS eclipse through the actual K2 sampling and fit it again."""

import numpy as np
import pandas as pd
from scipy.interpolate import PchipInterpolator
from scipy.stats import spearmanr

from .core import DAY, DERIVED, RESULTS, table, targets, write_csv
from .hi_fetch import TIC
from .hi_k2 import CADENCE, read
from .hi_k2_test import flatten
from .hi_tess import exposures, midpoint
from .orbit import rms
from .tess import fit_window, profile, windows


def shape(o):
    """Use the full, gap-free TESS S72 primary events, centred by half-depth crossings."""
    with np.load(DERIVED / "curves.npz", allow_pickle=False) as z:
        t, y = z[f"t{TIC}_s72"][:, :2].T
    grid = np.arange(-6000, 6001, 100)
    rows = []
    for _, i, s in exposures(o, t, 0.0):
        centre = midpoint(s, y[i])[0]
        out = abs(s) >= 4800
        base = np.polynomial.Polynomial.fit(s[out], y[i][out], 2)
        fraction = 1 - y[i] / base(s)
        loss = np.interp(grid, s - centre, fraction)
        rows.append(loss / np.max(loss))
    curve = np.median(rows, axis=0)
    curve[abs(grid) > 5200] = 0
    symmetric = (curve + curve[::-1]) / 2
    return pd.DataFrame(dict(s=grid, n=len(rows), median=curve, sym=symmetric))


def integrate(grid, loss, dt):
    """Integral of the empirical loss shape over each K2 integration."""
    fn = PchipInterpolator(grid, loss).antiderivative()

    def evaluate(x):
        return (
            fn(np.clip(x + dt / 2, grid[0], grid[-1])) - fn(np.clip(x - dt / 2, grid[0], grid[-1]))
        ) / dt

    return evaluate


def baseline(t, y, s):
    """Predict the out-of-eclipse curvature from nearby data only."""
    idx = (abs(t) < 0.17) & (abs(t) > 0.055)
    if idx.sum() < 8 or np.sum(t[idx] < 0) < 3 or np.sum(t[idx] > 0) < 3:
        return None
    x = t[idx]
    z = y[idx]
    # Moderate flares in the flanks should not dictate an interpolation.
    w = np.ones(len(x))
    for _ in range(5):
        curve = np.polynomial.Polynomial.fit(x, z, 4, w=w)
        err = z - curve(x)
        scatter = 1.4826 * np.median(abs(err - np.median(err)))
        w = np.sqrt(np.minimum(1, 1.5 * scatter / np.maximum(abs(err), 1e-14)))
    return curve(s)


def experiment(o, obs, data, models, empirical):
    t = data["t"]
    raw = data["flux"]
    f = flatten(o, t, raw, data["motion"])
    norm = f / np.median(f)
    full = (t - o.epoch_btjd) / o.inner_days
    seconds = o.inner_days * DAY
    dt = CADENCE / o.inner_days
    profiles = {
        name: integrate(empirical.s.to_numpy(), empirical[name].to_numpy(), dt * seconds)
        for name in ["median", "sym"]
    }
    rows = []
    for shift in (0.0, 0.25, 0.75):
        for k, i, a in windows(o, t - shift * o.inner_days):
            if k % 1 or k not in models.index:
                continue
            if shift == 0.0:
                depth = obs.loc[k].depth_pct / 100
                observed = obs.loc[k].offset_s
                curve = baseline(full - k, norm, a)
                settings = {"flat": np.ones(len(i)), "flanks": curve}
            else:
                depth = 0.03
                observed = np.nan
                settings = {"other_phase": norm[i]}
            for key, base in settings.items():
                if base is None:
                    continue
                for name in ["linear", "pipeline"]:
                    when = models.loc[k, name]
                    offsets = seconds * a - when
                    trial = {
                        **{p: evaluate(offsets) for p, evaluate in profiles.items()},
                        "matched": profile(offsets / seconds, o.sigma_phase, dt),
                    }
                    for source, loss in trial.items():
                        flux = base - depth * loss
                        delta, depth_out, res, _ = fit_window(a, flux - 1, o.sigma_phase, dt)
                        rows.append(
                            dict(
                                cycle=int(k),
                                phase=shift,
                                method=key,
                                model=name,
                                profile=source,
                                input_s=when,
                                observed_s=observed,
                                recovered_s=delta * seconds,
                                bias_s=delta * seconds - when,
                                observed_minus_simulated_s=observed - delta * seconds,
                                injected_pct=depth * 100,
                                depth_pct=depth_out * 100,
                                rms_ppm=res * 1e6,
                            )
                        )
    return pd.DataFrame(rows)


def summary(df):
    keys = ["phase", "method", "model", "profile"]
    rows = []
    for vals, b in df.groupby(keys):
        bias = b.bias_s.to_numpy()
        eta = b.observed_minus_simulated_s
        corr = np.nan
        if vals[0] == 0.0 and vals[-1] != "matched":
            corr = spearmanr(b.bias_s, b.observed_s - b.input_s).statistic
        rows.append(
            dict(
                zip(keys, vals, strict=True),
                n=len(b),
                median_bias_s=np.median(bias),
                rms_bias_s=rms(bias),
                p90_abs_s=np.quantile(abs(bias), 0.9),
                max_abs_s=max(abs(bias)),
                measured_minus_sim_median_s=eta.median() if vals[0] == 0.0 else np.nan,
                measured_minus_sim_rms_s=rms(eta) if vals[0] == 0.0 else np.nan,
                rho_bias_residual=corr,
            )
        )
    return pd.DataFrame(rows)


def run():
    o = targets().loc[TIC]
    obs = table("hi-k2-events", RESULTS)
    obs = obs[(obs.method == "sap") & (obs.phase == 0)].set_index("cycle")
    predictions = table("hi-k2-predictions", RESULTS).pivot(
        index="cycle", columns="model", values="offset_s"
    )
    empirical = shape(o)
    sim = experiment(o, obs, read(), predictions, empirical)
    checks = summary(sim)
    for key, d in [("shape", empirical), ("recovery", sim), ("bias", checks)]:
        write_csv(d, RESULTS / f"hi-k2-{key}.csv")
    print(
        checks[(checks.profile == "median") & (checks.model == "pipeline")]
        .round(2)
        .to_string(index=False)
    )


if __name__ == "__main__":
    run()
