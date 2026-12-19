"""Predict mid-eclipse times by season. Training and scoring use sector medians."""

import argparse
from pathlib import Path

import numpy as np
import pandas as pd

from .core import DAY, DERIVED, PRIMARY, RESULTS, table, targets, write_csv
from .orbit import design, elements, gaia_days, orbit, projected, rms, solve, summaries


def groups(o, n, gap=85.0):
    return np.cumsum(np.diff(n, prepend=n[0]) * o.inner_days > gap)


def validate(a, y, group):
    errors = np.empty(len(y))
    for k in np.unique(group):
        test = group == k
        errors[test] = y[test] - a[test] @ solve(a[~test], y[~test])
    return errors


def timing_fit(o, events):
    s = summaries(events, o.name)
    x = design(o, s.cycle.to_numpy())
    y = s.offset.to_numpy()
    return solve(x, y)


def trapezoid(x, flat, edge, exposure):
    """Average a symmetric unit-depth trapezoid over an exposure."""

    def area(d):
        u = np.abs(d)
        v = np.clip(u - flat, 0, edge)
        return np.sign(d) * (np.minimum(u, flat) + v - 0.5 * v * v / edge)

    return (area(x + exposure / 2) - area(x - exposure / 2)) / exposure


def folded(o, arrays, sector):
    """Time the pooled primary eclipse without assuming a Gaussian shape."""
    from scipy.optimize import least_squares

    t, f = arrays[f"t{o.name}_s{sector}"][:, :2].T
    duration = np.median(np.diff(t)) / o.inner_days
    phase = (t - o.epoch_btjd) / o.inner_days
    q = phase - np.rint(phase)
    good = abs(q) < 0.1
    u = q[good]
    y = 100 * (f[good] / np.median(f) - 1)
    x = np.polynomial.polynomial.polyvander(u / 0.1, 2)

    def residual(p):
        return x @ p[:3] - p[3] * trapezoid(u - p[4], p[5], p[6], duration) - y

    result = least_squares(
        residual,
        [0, 0, 0, 3, 0, 0.004, 0.045],
        bounds=([-50, -50, -50, 0.1, -0.025, 0, 0.001], [50, 50, 50, 25, 0.025, 0.05, 0.09]),
        loss="soft_l1",
        f_scale=0.2,
        x_scale="jac",
    )
    if not result.success:
        raise RuntimeError(result.message)
    return result.x[4] * o.inner_days * DAY


def historical(o, events):
    """Fit the original seven TARS epochs. Do not use sector 100 to choose the clock."""
    src = table("tars")
    tars = src[src.tic == o.name].sort_values("s")
    if list(tars.s) != [11, 12, 38, 39, 65, 66, 93]:
        raise ValueError("The original training sample changed")
    t = tars.Epoch.to_numpy()
    n = np.rint((t - o.epoch_btjd) / o.inner_days)
    p, e = np.polyfit(n, t, 1)
    if abs(p - o.inner_days) > 1.0e-10 or abs(e - o.epoch_btjd) > 1.0e-7:
        raise ValueError("Reference ephemeris changed")
    b = np.column_stack([np.ones_like(n), n, orbit(o, t)[0]])
    a = solve(b, (t - e - p * n) * DAY)
    original = (design(o, np.array([1886])) @ a).item()
    take = events[(events.tic == o.name) & (events.sector == 100) & (events.cycle % 1 == 0)].copy()
    take["predicted_s"] = design(o, take.cycle) @ a
    take["prediction_error_s"] = take.offset_s - take.predicted_s
    return original, take[["tic", "cycle", "btjd", "offset_s", "predicted_s", "prediction_error_s"]]


def phase_scan(o, s, group):
    """Use shifted periastra as a specificity diagnostic. This is not a null distribution."""
    angles = np.arange(720) / 720.0
    params = np.tile(elements(o), (len(angles), 1))
    params[:, -1] += o.period * angles
    cycle = s.cycle.to_numpy()
    shape, _ = projected(gaia_days(o.epoch_btjd + cycle * o.inner_days), params)
    x = np.column_stack((np.ones_like(cycle), cycle))
    err = [rms(validate(np.column_stack([x, z]), s.offset.to_numpy(), group)) for z in shape]
    return pd.DataFrame(dict(tic=o.name, phase_shift=angles, rms_s=err))


def transfer(o, events):
    """Fit the deep times, transfer to shallow events with a single constant phase offset."""
    d = summaries(events, o.name)
    s = summaries(events, o.name, True)
    if not d.index.equals(s.index):
        raise ValueError("Mismatched sectors for phase transfer")
    a = design(o, d.cycle)
    b = design(o, s.cycle)
    g = groups(o, d.cycle.to_numpy())
    errors = []
    for cols in (2, 3):
        r = np.empty(len(d))
        for j in np.unique(g):
            train = g != j
            coef = solve(a[train, :cols], d.offset[train].to_numpy())
            v = s.offset.to_numpy() - b[:, :cols] @ coef
            r[~train] = v[~train] - np.mean(v[train])
        errors.append(rms(r))
    return errors


def evaluate(folder):
    stars = targets()
    events = table("events", DERIVED)
    sens = table("sensitivity", DERIVED)
    impacts, values, shifts, summary, orders = [], [], [], [], []
    for tic, o in stars.iterrows():
        s = summaries(events, tic)
        shallow = summaries(events, tic, True)
        entry = dict(
            tic=tic,
            sectors=len(s),
            deep_n=s.n.sum(),
            shallow_n=shallow.n.sum(),
            primary_pct=s.depth.median(),
            secondary_pct=shallow.depth.median(),
        )
        summary.append(entry)
        if tic not in PRIMARY:
            continue
        n = s.cycle.to_numpy()
        g = groups(o, n)
        x = design(o, n)
        other = stars.loc[next(t for t in PRIMARY if t != tic)]
        fake = orbit(other, o.epoch_btjd + n * o.inner_days)[0]
        trials = {
            "fixed": x[:, :2],
            "quadratic": np.column_stack([x[:, :2], (n / 1000) ** 2]),
            "other_orbit": np.column_stack([x[:, :2], fake]),
            "gaia": x,
        }
        y = s.offset.to_numpy()
        b = solve(x, y)
        scores = {k: validate(mat, y, g) for k, mat in trials.items()}
        scale0, scale1 = transfer(o, events)
        entry.update(
            groups=len(np.unique(g)),
            epoch_shift_s=b[0],
            period_shift_s=b[1],
            scale=b[2],
            fixed_rms_s=rms(scores["fixed"]),
            quadratic_rms_s=rms(scores["quadratic"]),
            other_rms_s=rms(scores["other_orbit"]),
            gaia_rms_s=rms(scores["gaia"]),
            transfer_fixed_s=scale0,
            transfer_gaia_s=scale1,
        )
        test = phase_scan(o, s, g)
        shifts.append(test)
        entry["phase_as_good"] = int((test.rms_s <= test.rms_s.iloc[0] + 1.0e-7).sum())
        for i, sec in enumerate(s.index):
            values.append(
                dict(
                    tic=tic,
                    sector=sec,
                    group=g[i],
                    cycle=n[i],
                    btjd=s.btjd.loc[sec],
                    n=s.n.loc[sec],
                    observed_s=y[i],
                    fit_s=x[i] @ b,
                    **{k + "_error_s": res[i] for k, res in scores.items()},
                )
            )
        for j in range(3, int(g.max()) + 1):
            train = g < j
            for k in np.where(g == j)[0]:
                pred = {
                    name + "_error_s": y[k] - mat[k] @ solve(mat[train], y[train])
                    for name, mat in trials.items()
                }
                orders.append(dict(tic=tic, group=j, sector=s.index[k], **pred))
        with np.load(DERIVED / "curves.npz", allow_pickle=False) as curves:
            trap = np.array([folded(o, curves, sec) for sec in s.index])
        choices = sens[sens.tic == tic].set_index("sector").loc[s.index]
        variations = {
            "nominal": s,
            "secondary": shallow,
            "trapezoid": s.assign(offset=trap),
            "no_boundary": summaries(events[~events.boundary], tic, True),
        }
        for label in ["tight", "wide", "cubic"]:
            variations[label] = s.assign(offset=choices[label + "_s"])
        for name, selected in variations.items():
            a = design(o, selected.cycle.to_numpy())
            measured = selected.offset.to_numpy()
            impacts.append(
                dict(
                    tic=tic,
                    setting=name,
                    scale=solve(a, measured)[2],
                    fixed_s=rms(validate(a[:, :2], measured, g)),
                    gaia_s=rms(validate(a, measured, g)),
                    latest_offset_s=measured[-1],
                )
            )
        print(
            tic,
            "fixed, quadratic, other orbit and Gaia",
            np.round([rms(e) for e in scores.values()], 1),
            "phase shifts as good",
            entry["phase_as_good"],
            "/ 720",
        )
    original, history = historical(stars.loc[PRIMARY[0]], events)
    print(
        "cycle 1886 forecast",
        original,
        "17-event median",
        history.offset_s.median(),
        "event-wise median absolute error",
        history.prediction_error_s.abs().median(),
    )
    for name, data in [
        ("timing", pd.DataFrame(summary)),
        ("sectors", pd.DataFrame(values)),
        ("forecast-replay", history),
        ("timing-sensitivity", pd.DataFrame(impacts)),
        ("phase-scan", pd.concat(shifts)),
        ("chronological", pd.DataFrame(orders)),
    ]:
        write_csv(data, folder / f"{name}.csv")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=RESULTS)
    evaluate(parser.parse_args().out)
