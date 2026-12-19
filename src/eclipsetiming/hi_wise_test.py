"""Transfer the optical clocks to W1 and W2 and test the sensitivity to observing visits."""

import argparse
from dataclasses import dataclass
from pathlib import Path

import numpy as np
import pandas as pd

from .core import DAY, DERIVED, PRIMARY, RESULTS, table, targets, write_csv
from .hi_fetch import TIC
from .hi_history import Schedule
from .hi_transfer import schedules
from .orbit import orbit
from .predictions import fits
from .timing import trapezoid

TRIALS = 20000
SEED = 464808
BANDS = ("w1", "w2")


@dataclass
class Clock:
    epoch: float
    period: float
    model: Schedule
    flat: float
    edge: float
    sigma: float

    def phase(self, o, t):
        ref = (t - self.epoch) / self.period
        cycles = np.rint(ref)
        z, _ = orbit(o, self.epoch + cycles * self.period)
        return ref - self.model.delay(cycles, z) / (DAY * self.period)

    def pulse(self, q):
        d = q - np.rint(q)
        if self.sigma > 0:
            return np.exp(-0.5 * (d / self.sigma) ** 2)
        return trapezoid(d, self.flat, self.edge, 8 / (DAY * self.period))

    def core(self):
        return self.sigma * np.sqrt(2 * np.log(2)) if self.sigma > 0 else self.flat + self.edge / 2


def choices(o):
    if o.name in PRIMARY:
        data = table("early-clocks", RESULTS)
        models = data[
            (data.tic == o.name) & (data.source == "aperture") & (data["shape"] == "trapezoid")
        ]
        return "outer", {
            r.model: Clock(
                r.epoch,
                r.period,
                Schedule(r.epoch_adjust_s, r.period_adjust_s, 0.0, r.scale),
                r.flat,
                r.edge,
                0.0,
            )
            for r in models.itertuples()
        }
    if o.name == TIC:
        best = "velocity"
        params = schedules(o)
    else:
        best = "wide"
        a, b = fits(o, table("events", DERIVED))
        params = {"constant": Schedule(a[0], a[1], 0, 0), "wide": Schedule(b[0], b[1], 0, b[2])}
    return best, {
        k: Clock(o.epoch_btjd, o.inner_days, c, 0, 0, o.sigma_phase) for k, c in params.items()
    }


def project(x):
    left, s, _ = np.linalg.svd(x, full_matrices=False)
    return left[:, s > s[0] * 1e-10]


def remove(x, basis):
    return x - basis @ (basis.T @ x)


def design(t, group, phase, trend):
    visits = []
    for g in np.unique(group):
        i = group == g
        visits.append(i)
        if trend and sum(i) >= 4 and np.ptp(t[i]) > 0.05:
            visits.append(i * (t - t[i].mean()))
    a = phase * 2 * np.pi
    return np.column_stack([*visits, np.sin(a), np.cos(a), np.sin(2 * a), np.cos(2 * a)])


def gain(q, clock, weight, basis, res):
    pulse = remove(clock.pulse(q) * weight, basis)
    a = pulse @ res
    b = pulse @ pulse
    if b < 1e-7:
        raise ValueError("No phase coverage")
    return pulse, a, b


def sample(d, selection):
    x = d[d[selection]].sort_values("btjd").copy()
    x["visit"] = (x.btjd.diff().fillna(0) > 10.0).cumsum()
    count = x.groupby(["visit", "band"]).band.transform("size")
    return x[count >= 5].copy()


def fit(d, clock, q, reference, trend):
    """Remove the visit and common orbital terms, fit the half-cycle dip as nuisance."""
    y = d.magnitude.to_numpy()
    flux = 10 ** (-0.4 * (y - np.median(y)))
    w = 1 / (0.4 * np.log(10) * d.mag_error.to_numpy())
    visit = d.visit.to_numpy()
    t = d.btjd.to_numpy()
    u = design(t, visit, reference, trend)
    base = project(w[:, None] * u)
    clean = remove((1 - flux) * w, base)
    shallow = clock.pulse(q - 0.5) * w
    secondary = remove(shallow, base)
    if secondary @ secondary < 1e-7:
        basis = base
    else:
        basis = np.column_stack([base, secondary / np.linalg.norm(secondary)])
    res = remove(clean, basis)
    pulse, a, b = gain(q, clock, w, basis, res)
    beta = a / b
    resid = res - beta * pulse
    both = clean - beta * remove(clock.pulse(q) * w, base)
    other = secondary @ both / (secondary @ secondary) if secondary @ secondary >= 1e-7 else np.nan
    info = []
    core = abs(q - np.rint(q)) <= clock.core()
    for g in np.unique(visit):
        i = visit == g
        info.append(
            dict(
                visit=g,
                n=i.sum(),
                core=sum(core[i]),
                btjd=np.median(t[i]),
                num=pulse[i] @ res[i],
                den=pulse[i] @ pulse[i],
                contrib=pulse[i] @ resid[i],
            )
        )
    blocks = pd.DataFrame(info)
    scatter = np.sqrt(sum(resid**2) / max(1, len(resid) - basis.shape[1] - 1))
    err = np.sqrt(np.sum(blocks.contrib**2) * len(blocks) / max(1, len(blocks) - 1)) / b
    row = dict(
        n=len(t),
        visits=len(blocks),
        near=core.sum(),
        eclipses=len(np.unique(np.rint(q[core]))),
        core_visits=sum(blocks.core > 0),
        fraction_max=(blocks.den / b).max(),
        effective_visits=b * b / np.sum(blocks.den**2),
        depth_pct=100 * beta,
        shallow_pct=100 * other,
        formal_error_pct=100 / np.sqrt(b),
        rescaled_error_pct=100 * scatter / np.sqrt(b),
        visit_error_pct=100 * err,
        coefficient=a / np.sqrt(b),
        weighted_gain=max(0, a) ** 2 / b,
        leftover=sum((res - max(0, beta) * pulse) ** 2),
        scatter_pct=100 * np.sqrt(np.mean((resid / w) ** 2)),
    )
    return row, blocks, (q, clock, w, basis, res, visit)


def shuffle(config, shifts):
    q, clock, w, basis, res, group = config
    score = []
    for i in range(0, shifts.shape[0], 512):
        delta = shifts[i : i + 512, group].T
        template = clock.pulse(q[:, None] - delta) * w[:, None]
        pulse = remove(template, basis)
        norm = np.sqrt(np.sum(pulse * pulse, axis=0))
        num = res @ pulse
        score.extend(np.divide(num, norm, out=np.zeros_like(num), where=norm > 1e-6))
    return np.asarray(score)


def assess(o, d, draws):
    key, clocks = choices(o)
    rows = []
    contributions = []
    null = []
    config = {}
    for selection, trend in [
        ("standard", False),
        ("standard", True),
        ("relaxed", False),
        ("unsaturated", False),
    ]:
        s = sample(d, selection)
        for band in BANDS:
            band_data = s[s.band == band]
            if len(band_data) < 25 or band_data.visit.nunique() < 4:
                continue
            t = band_data.btjd.to_numpy()
            reference = clocks[key].phase(o, t)
            for name, clock in clocks.items():
                q = clock.phase(o, t)
                meta = dict(
                    tic=o.name,
                    selection=selection,
                    trend=trend,
                    band=band,
                    clock=name,
                    preferred=name == key,
                )
                try:
                    values, pieces, params = fit(band_data, clock, q, reference, trend)
                except ValueError as ex:
                    if str(ex) != "No phase coverage":
                        raise
                    continue
                if selection == "standard" and not trend and key == name:
                    config[band] = params
                    held = []
                    for g in pieces.visit:
                        ok = (band_data.visit != g).to_numpy()
                        try:
                            trial, _, _ = fit(band_data[ok], clock, q[ok], reference[ok], trend)
                            held.append(trial["depth_pct"])
                        except ValueError as ex:
                            if str(ex) != "No phase coverage":
                                raise
                            held.append(np.nan)
                    pieces["omitted_pct"] = held
                    pieces["band"] = band
                    pieces["tic"] = o.name
                    contributions.append(pieces)
                    values["omit_low_pct"] = pieces.omitted_pct.min()
                    values["omit_high_pct"] = pieces.omitted_pct.max()
                rows.append(dict(**meta, **values))
    if config:
        # A given visit has a single phase shift for both bands, even if its masks differ.
        rng = np.random.default_rng(SEED + o.name)
        shifts = rng.random((draws, 1 + max(int(v[-1].max()) for v in config.values())))
        actual = {}
        samples = {}
        for band, payload in config.items():
            actual[band] = shuffle(payload, shifts[:1] * 0)[0]
            samples[band] = shuffle(payload, shifts)
        if len(config) == 2:
            actual["pair"] = (actual["w1"] + actual["w2"]) / np.sqrt(2)
            samples["pair"] = (samples["w1"] + samples["w2"]) / np.sqrt(2)
        for band, z in actual.items():
            v = samples[band]
            count = int(np.sum(v >= z))
            p = (count + 1) / (draws + 1)
            null.append(
                dict(
                    tic=o.name,
                    clock=key,
                    band=band,
                    draws=draws,
                    score=z,
                    q95=np.quantile(v, 0.95),
                    q99=np.quantile(v, 0.99),
                    exceed=count,
                    phase_p=p,
                    four_target_bound=min(1.0, 4 * p),
                )
            )
    return rows, contributions, null


def run(folder, draws):
    if folder == RESULTS and draws != TRIALS:
        raise ValueError("Use another directory for a trial run")
    d = table("hi-wise", DERIVED)
    rows = []
    visits = []
    null = []
    for tic, o in targets().iterrows():
        estimates, parts, shifts = assess(o, d[d.tic == tic], draws)
        rows.extend(estimates)
        visits.extend(parts)
        null.extend(shifts)
    measurements = pd.DataFrame(rows)
    contrasts = []
    for _, part in measurements.groupby(["tic", "band", "selection", "trend"]):
        ref = part[part.clock == "constant"]
        if len(ref) == 0:
            continue
        contrasts.append(part.assign(improvement=ref.leftover.item() - part.leftover))
    result = pd.concat(contrasts, ignore_index=True)
    check = pd.DataFrame(null)
    for name, frame in [
        ("test", result),
        ("visits", pd.concat(visits, ignore_index=True)),
        ("null", check),
    ]:
        write_csv(frame, folder / ("hi-wise-" + name + ".csv"))
    print(
        result.query("selection=='standard' and not trend and preferred")[
            [
                "tic",
                "band",
                "n",
                "near",
                "visits",
                "core_visits",
                "depth_pct",
                "visit_error_pct",
                "omit_low_pct",
                "omit_high_pct",
                "improvement",
            ]
        ]
        .round(3)
        .to_string(index=False)
    )
    print(check[check.band == "pair"].round(4).to_string(index=False))


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out", type=Path, default=RESULTS)
    p.add_argument("--draws", type=int, default=TRIALS)
    args = p.parse_args()
    run(args.out, args.draws)
