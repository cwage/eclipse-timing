"""Three epochs remove the choice of constant period and time origin from a timing test."""

import numpy as np
import pandas as pd

from .core import DAY, DERIVED, RESULTS, C, table, targets, write_csv
from .hi_fetch import TIC
from .orbit import (
    covariance,
    design,
    elements,
    gaia_days,
    orbit,
    orbit_table,
    projected,
    rms,
    solve,
    summaries,
)
from .spectra import Spectra, ca_velocity, search
from .spectral_tests import blocks
from .velocity_clock import iteration, light_seconds

SAMPLES = 20000
SEED = 350100733


def contrast(n):
    """Weights for observed middle epoch minus a line through the endpoints."""
    n = np.asarray(n, dtype=float)
    if n.shape != (3,) or not np.all(np.diff(n) > 0):
        raise ValueError("Need three ordered epochs")
    u = (n[1] - n[0]) / (n[2] - n[0])
    return np.array([u - 1.0, 1.0, -u])


def events():
    k = table("hi-k2-events", RESULTS)
    t = table("events", DERIVED)
    k = k[(k.method == "sap") & (k.phase == 0)]
    t = t[(t.tic == TIC) & (t.cycle % 1 == 0)]
    return [part.sort_values("cycle") for part in (k, t[t.sector.isin([45, 46])], t[t.sector == 72])]


def point(d):
    return d.cycle.median(), d.offset_s.median()


def nominal():
    n, y = np.array([point(d) for d in events()]).T
    return n, y


def compare_three(o, n, y, scale):
    a = contrast(n)
    mat = design(o, n)
    z = mat[:, 2]
    effect = a @ y
    predicted = scale * (a @ z)
    slopes = np.diff(y) / np.diff(n)
    return dict(
        k2_cycle=n[0],
        early_cycle=n[1],
        late_cycle=n[2],
        k2_offset_s=y[0],
        early_s=y[1],
        late_s=y[2],
        straight_s=y[1] - effect,
        observed_s=effect,
        unit_scale_s=a @ z,
        scale=scale,
        predicted_s=predicted,
        residual_s=effect - predicted,
        k2_residual_s=(effect - predicted) / a[0],
        fit_scale=effect / (a @ z),
        first_interval_period_s=slopes[0],
        second_interval_period_s=slopes[1],
        min_uniform_s=abs(effect) / 2,
        min_early_late_if_k2_known_s=abs(effect) / (1 - a[2]),
        min_k2_if_tess_60s=max(0.0, (abs(effect) - 60 * (1 - a[2])) / abs(a[0])),
    )


def reductions(o, scale):
    data = table("hi-k2-events", RESULTS)
    t = table("events", DERIVED)
    s = summaries(t, TIC)
    sens = table("sensitivity", DERIVED).query("tic==@TIC").set_index("sector").loc[s.index]
    half = table("hi-tess-half", RESULTS).set_index("sector").loc[s.index]
    choices = {}
    for method, d in data[data.phase == 0].groupby("method"):
        choices[method] = point(d)
        if method == "sap":
            for side in ("first", "last"):
                choices[method + "_" + side] = point(d[d.half == side])
    sets = {"primary": nominal()[0][1:].copy()}
    vals = {"primary": nominal()[1][1:].copy()}
    x = s.cycle.to_numpy()
    r = s.offset.to_numpy()
    for k, name in enumerate(["45", "46"]):
        sets["sector" + name] = x[[k, 2]]
        vals["sector" + name] = r[[k, 2]]
    for block, names, n in [
        (sens, ["tight_s", "wide_s", "cubic_s"], x),
        (half, ["half_s", "levels_s", "linear_s"], half.cycle.to_numpy()),
    ]:
        for name in names:
            sets[name] = np.array([np.mean(n[:2]), n[2]])
            yr = block[name].to_numpy()
            vals[name] = np.array([np.mean(yr[:2]), yr[2]])
    rows = []
    for method, (kn, ky) in choices.items():
        for key, time in sets.items():
            r = compare_three(o, np.r_[kn, time], np.r_[ky, vals[key]], scale)
            rows.append(dict(k2=method, tess=key, **r))
    return pd.DataFrame(rows)


def velocity_omissions(o):
    """Reuse the short-period search peak, independently refit each subsample near it."""
    s = Spectra.load(TIC)
    t = s.t
    p, v = orbit(o, t)
    group = blocks(t)
    width = 0.5 / np.ptp(t)
    n, offset = nominal()
    x = design(o, n)
    coeff = table("velocity-coefficients", RESULTS)
    rows = []
    for name, obs in [("pipeline", s.v), ("calcium", ca_velocity(s.flux))]:
        period, _ = search(t, obs)
        for harmonic in (False, True):
            meta = coeff[
                (coeff.tic == TIC) & (coeff.estimator == name) & (coeff.harmonic == harmonic)
            ].iloc[0]
            for j in [-1, *np.unique(group)]:
                ok = group != j
                fit = iteration(t[ok], obs[ok], p[ok], v[ok], 1 / period, width, harmonic)
                scale = fit.pop("scale")
                if j == -1 and abs(scale - meta.scale) > 1e-8:
                    raise ValueError("Independent velocity scale changed")
                values = compare_three(o, n, offset, scale)
                dt = offset - scale * x[:, 2]
                residual = dt - x[:, :2] @ solve(x[:, :2], dt)
                rows.append(
                    dict(
                        estimator=name,
                        harmonic=harmonic,
                        omitted=j,
                        count=int(sum(ok)),
                        first_omitted=t[~ok].min() if j != -1 else np.nan,
                        last_omitted=t[~ok].max() if j != -1 else np.nan,
                        timing_rms_s=rms(residual),
                        beats_line=abs(values["residual_s"]) < abs(values["observed_s"]),
                        **fit,
                        **values,
                    )
                )
    return pd.DataFrame(rows)


def k2_predictions(o):
    """Re-estimate the basic ephemeris after changing the TESS baseline."""
    t = table("events", DERIVED)
    s = summaries(t, TIC)
    a = table("sensitivity", DERIVED).query("tic==@TIC").set_index("sector").loc[s.index]
    a["main"] = s.offset
    a["mean"] = t[(t.tic == TIC) & (t.cycle % 1 == 0)].groupby("sector").offset_s.mean()
    vel = table("velocity-coefficients", RESULTS).query("tic==@TIC and harmonic==False")
    clocks = {"linear": 0.0, **dict(zip(vel.estimator, vel.scale, strict=True))}
    n, y = nominal()
    xx = design(o, [n[0]])[0]
    rows = []
    for method in ("main", "mean", "tight_s", "wide_s", "cubic_s"):
        for omit in [0, *s.index]:
            mask = s.index != omit
            d = a.loc[mask, method].to_numpy()
            x = design(o, s.cycle[mask].to_numpy())
            for key, k in clocks.items():
                b = solve(x[:, :2], d - k * x[:, 2])
                pred = xx[:2] @ b + k * xx[2]
                rows.append(
                    dict(
                        reduction=method,
                        omitted=omit,
                        model=key,
                        n=len(d),
                        span=np.ptp(x[:, 1]),
                        predicted_s=pred,
                        observed_s=y[0],
                        error_s=y[0] - pred,
                        period_change_s=b[1],
                    )
                )
    return pd.DataFrame(rows)


def sample_times(rng, sets, lens):
    draws = []
    for d, width in zip(sets, lens, strict=True):
        y = d.offset_s.to_numpy()
        n = len(y)
        starts = rng.integers(0, n, (SAMPLES, (n + width - 1) // width))
        ix = ((starts[:, :, None] + np.arange(width)) % n).reshape(SAMPLES, -1)[:, :n]
        draws.append(np.median(y[ix], axis=1))
    return np.column_stack(draws)


def resample(o, scale):
    """Conditional on a fixed velocity scale. Neither block nor orbital draws model spot bias."""
    sets = events()
    n, y = nominal()
    a = contrast(n)
    rng = np.random.default_rng(SEED)
    cov = covariance(orbit_table(DERIVED).loc[o.source_id])
    pars = rng.multivariate_normal(elements(o), cov, SAMPLES, method="cholesky")
    z, _ = projected(gaia_days(o.epoch_btjd + n * o.inner_days), pars)
    distance = z @ a
    if np.any(abs(distance) < 1e-8):
        raise ValueError("No leverage on the scale in one draw")
    rows = []
    for widths in [(1, 1, 1), (5, 2, 2), (10, 5, 5), (15, 7, 7)]:
        offsets = sample_times(rng, sets, widths)
        measured = offsets @ a
        for name, model in [
            ("catalogue", distance),
            ("fixed", np.full(SAMPLES, a @ design(o, n)[:, 2])),
        ]:
            values = dict(
                k2_s=offsets[:, 0],
                early_s=offsets[:, 1],
                late_s=offsets[:, 2],
                observed_s=measured,
                model_s=model * scale,
                error_s=measured - model * scale,
                scale=measured / model,
                min_uniform_s=abs(measured) / 2,
            )
            for key, samples in values.items():
                q = np.percentile(samples, [2.5, 16, 50, 84, 97.5])
                rows.append(
                    dict(
                        k2_block=widths[0],
                        tess_block=widths[1],
                        orbit=name,
                        quantity=key,
                        trials=SAMPLES,
                        low=q[0],
                        p16=q[1],
                        median=q[2],
                        p84=q[3],
                        high=q[4],
                        share_negative=np.mean(samples < 0),
                        beats_line=np.mean(abs(measured - model * scale) < abs(measured)),
                    )
                )
    return pd.DataFrame(rows)


def drift(o):
    """Estimate a local period from each run and compare to changing the cycle count by one."""
    sets = events()
    n, y = nominal()
    rows = []
    for j, s in enumerate(sets):
        k = s.cycle.to_numpy()
        x = np.column_stack([np.ones(len(k)), k - n[j]])
        b = solve(x, s.offset_s.to_numpy())
        e = s.offset_s.to_numpy() - x @ b
        rows.append(
            dict(
                sample=["K2", "TESS 2021", "TESS 2023"][j],
                cycles=np.ptp(k),
                n=len(s),
                median_offset=y[j],
                local_period_correction_s=b[1],
                rms_s=rms(e),
                change_turn_first_s=DAY * o.inner_days / (n[1] - n[0]),
                change_turn_second_s=DAY * o.inner_days / (n[2] - n[1]),
            )
        )
    return pd.DataFrame(rows)


def recenter(o):
    """Changing period before recomputing medians can slightly reorder the timings."""
    sets = events()
    n, y = nominal()
    a = contrast(n)
    res = []
    for shift in np.linspace(-1.5, 1.5, 61):
        med = [np.median(d.offset_s - shift * d.cycle) for d in sets]
        res.append(
            dict(
                period_shift_s=shift,
                period_days=o.inner_days + shift / DAY,
                fixed_median_s=a @ (y - n * shift),
                new_median_s=a @ med,
            )
        )
    return pd.DataFrame(res)


def run():
    o = targets().loc[TIC]
    omissions = velocity_omissions(o)
    primary = omissions.query("estimator=='pipeline' and not harmonic and omitted==-1").iloc[0]
    amp = light_seconds(o) * primary.fit_scale
    speed = 2 * np.pi * C * amp / (DAY * o.period * np.sqrt(1 - o.eccentricity**2))
    print("Photometric amplitude and speed", amp, speed)
    rows = reductions(o, primary.scale)
    print(rows.query("k2=='sap' and tess=='primary'").T.round(4).to_string())
    sim = resample(o, primary.scale)
    for key, d in [
        ("omissions", omissions),
        ("reductions", rows),
        ("sensitivity", k2_predictions(o)),
        ("sampling", sim),
        ("drift", drift(o)),
        ("epoch", recenter(o)),
    ]:
        write_csv(d, RESULTS / ("hi-three-" + key + ".csv"))


if __name__ == "__main__":
    run()
