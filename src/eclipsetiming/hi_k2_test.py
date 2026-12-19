"""Compare frozen eclipse predictions on K2. Repeat with independent measurement choices."""

import numpy as np
import pandas as pd
from scipy.optimize import minimize_scalar
from scipy.stats import spearmanr

from .core import DAY, RESULTS, table, targets, write_csv
from .hi_fetch import TIC
from .hi_k2 import BJD0, CADENCE, FIRST, LAST, ZERO, forecast, read
from .orbit import rms, solve
from .tess import measure, profile, windows

MID = (FIRST + LAST) / 2 + (ZERO - BJD0)
BS = 20000
SEED = 248817572


def blocks(n, length=5):
    """Circular blocks spanning roughly a week of consecutive primary events."""
    rng = np.random.default_rng(SEED)
    start = rng.integers(n, size=(BS, (n + length - 1) // length))
    return ((start[:, :, None] + np.arange(length)) % n).reshape(BS, -1)[:, :n]


def limits(values, ix):
    return np.percentile(np.median(np.asarray(values)[ix], axis=1), [2.5, 97.5])


def score(data, events, o, delta):
    """Unbinned sums of squared residuals, all on the same samples as the measured centres."""
    t = data["t"]
    y = data["flux"] / np.median(data["flux"]) - 1
    rows = []
    for k, i, a in windows(o, t):
        if k % 1:
            continue
        rec = events.loc[k]
        if len(i) != rec.exposures:
            raise ValueError("Mismatched window")
        x = np.polynomial.polynomial.polyvander(a / 0.1, 2)
        u = y[i] - x @ solve(x, y[i])
        seconds = o.inner_days * DAY
        pred = delta.loc[k]
        trans = profile(
            a[:, None] - pred.to_numpy()[None, :] / seconds, o.sigma_phase, CADENCE / o.inner_days
        )
        v = trans - x @ solve(x, trans)
        # Minimize ||u + depth v||^2 with a non-negative eclipse.
        depths = np.maximum(-np.sum(u[:, None] * v, axis=0) / np.sum(v * v, axis=0), 0)
        free = np.sum((u[:, None] + v * depths) ** 2, axis=0)
        fixed = np.sum((u[:, None] + v * 0.035) ** 2, axis=0)
        rows.append(
            pd.DataFrame(
                dict(
                    cycle=k,
                    model=pred.index,
                    half=rec.half,
                    exposures=len(i),
                    prediction_s=pred.to_numpy(),
                    observed_s=rec.offset_s,
                    residual_s=rec.offset_s - pred.to_numpy(),
                    depth_pct=100 * depths,
                    base_sse=u @ u,
                    free_sse=free,
                    fixed_sse=fixed,
                )
            )
        )
    return pd.concat(rows, ignore_index=True)


def compare(fits):
    result = []
    for subset in ["all", "first", "last"]:
        group = fits if subset == "all" else fits[fits.half == subset]
        wide = group.pivot(index="cycle", columns="model", values="free_sse")
        timing = group.pivot(index="cycle", columns="model", values="residual_s")
        ix = blocks(len(wide))
        for model, x in group.groupby("model"):
            errors = x.residual_s.to_numpy()
            ref = wide.linear - wide[model]
            ref_t = abs(timing.linear) - abs(timing[model])
            q0, q1 = limits(errors, ix)
            gt = np.mean(np.sum(ref.to_numpy()[ix], axis=1) > 0)
            vs = np.mean(np.sum(ref_t.to_numpy()[ix], axis=1) > 0)
            n = x.exposures.sum()
            result.append(
                dict(
                    subset=subset,
                    model=model,
                    n=len(x),
                    exposures=n,
                    observed_s=x.observed_s.median(),
                    predicted_s=x.prediction_s.median(),
                    median_error_s=np.median(errors),
                    lo_s=q0,
                    hi_s=q1,
                    rms_s=rms(errors),
                    median_abs_s=np.median(abs(errors)),
                    depth_pct=x.depth_pct.median(),
                    free_rms_ppm=1e6 * np.sqrt(x.free_sse.sum() / n),
                    fixed_rms_ppm=1e6 * np.sqrt(x.fixed_sse.sum() / n),
                    base_rms_ppm=1e6 * np.sqrt(x.base_sse.sum() / n),
                    closer_than_linear=(ref_t > 0).sum(),
                    free_better_than_linear=(ref > 0).sum(),
                    fraction_repeats_better_free=gt,
                    fraction_repeats_better_abs=vs,
                )
            )
    return pd.DataFrame(result)


def stats(events):
    out = []
    for (method, phase), subset in events.groupby(["method", "phase"]):
        for when in ["all", "first", "last"]:
            s = subset if when == "all" else subset[subset.half == when]
            lo, hi = limits(s.offset_s, blocks(len(s)))
            out.append(
                dict(
                    method=method,
                    phase=phase,
                    subset=when,
                    n=len(s),
                    boundary=s.boundary.sum(),
                    depth_pct=s.depth_pct.median(),
                    center_s=s.offset_s.median(),
                    lo_s=lo,
                    hi_s=hi,
                    spread_s=np.median(abs(s.offset_s - s.offset_s.median())),
                    q10_s=s.offset_s.quantile(0.1),
                    q90_s=s.offset_s.quantile(0.9),
                    rms_ppm=1e4 * s.rms_pct.median(),
                    rho_time=spearmanr(s.btjd, s.offset_s).statistic,
                    rho_depth=spearmanr(s.depth_pct, s.offset_s).statistic,
                    rho_pointing=spearmanr(s.roll, s.offset_s).statistic,
                )
            )
    return pd.DataFrame(out)


def roll_basis(motion):
    centered = motion - np.median(motion, axis=0)
    _, _, vec = np.linalg.svd(centered, full_matrices=False)
    v = vec[0] * np.sign(vec[0, 0])
    return centered @ v, centered @ np.array([-v[1], v[0]])


def flatten(o, t, flux, motion):
    """Estimate roll from adjacent differences away from both eclipses.

    Each 0.5-cycle segment gets its own smooth trend. Subtract only the
    common position terms, leaving broad stellar changes in place.
    """
    f = flux / np.median(flux) - 1
    phase = (t - o.epoch_btjd) / o.inner_days
    k = np.floor(phase * 2)
    a = phase - k / 2 - 0.25
    u, v = roll_basis(motion)
    basis = np.column_stack([u, u**2, u**3, u**4, v, v * u])
    xx = []
    yy = []
    for j in np.unique(k):
        i = (k == j) & (abs(a) < 0.18)
        if i.sum() < 12:
            continue
        base = np.polynomial.polynomial.polyvander(a[i] / 0.18, 4)
        xx.append(basis[i] - base @ solve(base, basis[i]))
        yy.append(f[i] - base @ solve(base, f[i]))
    x = np.vstack(xx)
    y = np.concatenate(yy)
    weight = np.ones(len(y))
    for _ in range(5):
        beta = solve(x * weight[:, None], y * weight)
        err = y - x @ beta
        sigma = 1.4826 * np.median(abs(err - np.median(err)))
        weight = np.sqrt(np.minimum(1, 1.5 * sigma / np.maximum(1e-15, abs(err))))
    return flux - np.median(flux) * (basis @ beta)


def tent(s, dt):
    """Triangle with half-depth width 71 min, averaged over a rectangular exposure."""
    w = 71 * 60

    def integral(x):
        return np.where(
            x < -w,
            0,
            np.where(x < 0, (x + w) ** 2 / (2 * w), np.where(x < w, w - (w - x) ** 2 / (2 * w), w)),
        )

    return (integral(s + dt / 2) - integral(s - dt / 2)) / dt


def triangle(o, t, f):
    norm = f / np.median(f) - 1
    for k, i, a in windows(o, t):
        s = a * o.inner_days * DAY
        x = np.polynomial.polynomial.polyvander(a / 0.1, 2)

        def fit(lag, sec=s, base=x, y=norm[i]):
            g = tent(sec - lag, CADENCE * DAY)
            design = np.column_stack((base, -g))
            beta = solve(design, y)
            return np.sum((y - design @ beta) ** 2), beta[-1]

        opt = minimize_scalar(
            lambda delta, fun=fit: fun(delta)[0], bounds=(-3300, 3300), method="bounded"
        )
        if not opt.success:
            raise ValueError("Failed K2 triangular fit")
        rss, d = fit(opt.x)
        yield (
            dict(
                cycle=k,
                btjd=o.epoch_btjd + k * o.inner_days + opt.x / DAY,
                offset_s=opt.x,
                depth_pct=100 * d,
                rms_pct=100 * np.sqrt(rss / len(i)),
                exposures=len(i),
                boundary=abs(opt.x) > 3299.9,
            ),
            i,
            None,
        )


def controls(o, t, flux):
    y = flux / np.median(flux) - 1
    rows = []
    for shift in (0.0, 0.25, 0.50, 0.75):
        # Fit a fixed centre, including negative estimates. Keep noise in control windows.
        for k, i, a in windows(o, t - shift * o.inner_days):
            if k % 1:
                continue
            x = np.polynomial.polynomial.polyvander(a / 0.10, 2)
            g = profile(a - 500 / (o.inner_days * DAY), o.sigma_phase, CADENCE / o.inner_days)
            design = np.column_stack((x, -g))
            b = solve(design, y[i])
            rows.append(
                dict(
                    phase=shift,
                    cycle=k + shift,
                    depth_pct=b[-1] * 100,
                    rms_ppm=1e6 * rms(y[i] - design @ b),
                    exposures=len(i),
                )
            )
    return pd.DataFrame(rows)


def extract(data, o):
    t = data["t"]
    f = data["flux"]
    roll, _ = roll_basis(data["motion"])
    large = data["pixels"][:, data["allpix"]].astype(float).sum(1)
    row, col = np.indices(data["mask"].shape)
    central = data["mask"] & (abs(col - 7) <= 3) & (abs(row - 6) <= 3)
    inner = data["pixels"][:, central].astype(float).sum(1)
    kept = flatten(o, t, f, data["motion"])
    rows = []
    settings: list[tuple[str, np.ndarray, dict]] = [
        ("sap", f, {}),
        ("all_pixels", large, {}),
        ("core", inner, {}),
        ("roll", kept, {}),
        ("core_roll", flatten(o, t, inner, data["motion"]), {}),
        ("linear", f, {"degree": 1}),
        ("cubic", f, {"degree": 3, "half": 0.115}),
        ("narrow", f, {"width": 0.85}),
        ("broad", f, {"width": 1.15}),
        ("triangle", f, {}),
    ]
    for name, counts, opts in settings:
        gen = triangle(o, t, f) if name == "triangle" else measure(o, t, counts, CADENCE, **opts)
        for rec, i, _ in gen:
            rows.append(
                dict(
                    method=name,
                    phase=rec["cycle"] % 1,
                    half="first" if rec["btjd"] < MID else "last",
                    roll=roll[i[np.argmin(abs(t[i] - rec["btjd"]))]],
                    **rec,
                )
            )
    return pd.DataFrame(rows)


def run():
    forecast()
    o = targets().loc[TIC]
    data = read()
    delta = table("hi-k2-predictions", RESULTS).pivot(index="cycle", columns="model", values="offset_s")
    events = extract(data, o)
    sap = events[(events.method == "sap") & (events.phase == 0)].set_index("cycle")
    if not sap.index.isin(delta.index).all():
        raise ValueError("No prior for at least one observed eclipse")
    timing = stats(events)
    fits = score(data, sap, o, delta)
    tests = compare(fits)
    ctrl = controls(o, data["t"], data["flux"])
    for name, values in [
        ("events", events),
        ("timing", timing),
        ("scores", fits),
        ("test", tests),
        ("controls", ctrl),
    ]:
        write_csv(values, RESULTS / f"hi-k2-{name}.csv")
    print(
        timing[(timing.phase == 0) & (timing.subset == "all")][
            ["method", "n", "center_s", "lo_s", "hi_s", "depth_pct", "rho_time"]
        ]
        .round(3)
        .to_string(index=False)
    )
    print(
        tests[tests.subset == "all"][
            [
                "model",
                "median_error_s",
                "median_abs_s",
                "free_rms_ppm",
                "fixed_rms_ppm",
                "closer_than_linear",
                "free_better_than_linear",
            ]
        ]
        .round(2)
        .to_string(index=False)
    )
    print(ctrl.groupby("phase").depth_pct.agg(["count", "median", "std"]).round(4))


if __name__ == "__main__":
    run()
