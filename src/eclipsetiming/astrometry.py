"""Estimate photocentre orbits from the individual Gaia along-scan measurements.

The period scan and subsequent fit never read catalogue orbital parameters.
Each field transit has one vote. Based on the earlier TESS project astrometric
check, extended to predict eclipse timing with the recovered 3D orbit.
"""

import argparse
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.optimize import least_squares

from .core import AU, DAY, DERIVED, PRIMARY, RAW, RESULTS, C, table, targets, write_csv
from .orbit import gaia_days, kepler, rms, solve, summaries
from .spectra import numbers, product, read_rvs


def visits(o):
    rows = []
    for r in product(o, "ASTROMETRY"):
        good = np.array([v.strip() == "true" for v in r["used_by_agis_al"][1:-1].split(",")])
        if good.sum() < 4:
            continue
        cols = {k: numbers(r[k])[good] for k in ("obs_time_tcb", "scan_pos_angle", "centroid_pos_al")}
        t = (cols["obs_time_tcb"].mean() + float(r["obs_time_bary_corr"])) / (DAY * 1.0e9) - 365.25 * 7.5
        a = np.deg2rad(cols["scan_pos_angle"])
        angle = np.arctan2(np.sin(a).mean(), np.cos(a).mean())
        rows.append(
            dict(
                tic=o.name,
                transit_id=r["transit_id"],
                days=t,
                angle_rad=angle,
                parallax_factor=float(r["parallax_factor_al"]),
                al_mas=cols["centroid_pos_al"].mean(),
                used=int(good.sum()),
            )
        )
    return pd.DataFrame(rows).sort_values("days")


def prepare(folder=DERIVED):
    data = []
    for tic, o in targets().iterrows():
        read_rvs(o).save(tic, folder)
        data.append(visits(o))
    write_csv(pd.concat(data), folder / "astrometry.csv")
    # Archive only the query results needed in the offline calculation.
    nss = folder / "nss.csv"
    raw = (RAW / "nss.csv").read_bytes()
    if not nss.exists():
        with nss.open("xb") as stream:
            stream.write(raw)
    elif nss.read_bytes() != raw:
        raise ValueError("Orbital catalogue copy differs from the downloaded data")


def basis(data):
    t = data.days.to_numpy()
    angle = data.angle_rad.to_numpy()
    u = np.column_stack([np.sin(angle), np.cos(angle)])
    return np.column_stack([u, u * t[:, None] / 365.25, data.parallax_factor])


def plane(t, p, e, phase):
    a = kepler(2 * np.pi * t / p + phase, e)
    return np.column_stack([np.cos(a) - e, np.sqrt(1 - e * e) * np.sin(a)])


def trajectory(h, t, params):
    xy = plane(t, *params)
    return np.column_stack([h, xy[:, :1] * h[:, :2], xy[:, 1:] * h[:, :2]])


def estimate(data):
    h = basis(data)
    t, y = data.days.to_numpy(), data.al_mas.to_numpy()
    baseline = solve(h, y)
    # Uniform frequency search. Initial phase is absorbed by four sky coefficients.
    rates = np.arange(1 / 5000, 1 / 60, 1 / 60000)
    score = []
    for f in rates:
        trig = 2 * np.pi * t[:, None] * f
        a = np.column_stack([h, h[:, :2] * np.cos(trig), h[:, :2] * np.sin(trig)])
        score.append(rms(y - a @ solve(a, y)))
    period = 1 / rates[np.argmin(score)]

    def objective(x):
        return y - trajectory(h, t, x[:3]) @ x[3:]

    bounds = ([period * 0.65, 0, -20] + [-np.inf] * 9, [period * 1.45, 0.92, 20] + [np.inf] * 9)
    fits = []
    for phase in np.arange(-np.pi, np.pi, 1.2):
        guess = [period, 0.12, phase]
        seed = np.r_[guess, solve(trajectory(h, t, guess), y)]
        trial = least_squares(
            objective, seed, bounds=bounds, loss="soft_l1", f_scale=0.08, x_scale="jac", max_nfev=1200
        )
        if trial.success:
            fits.append(trial)
    if not fits:
        raise RuntimeError("No converged orbit")
    return baseline, period, min(fits, key=lambda f: f.cost).x


def shape(x):
    # The unit coordinates of the two orbital axes are projected onto east and north.
    # Missing depth is determined up to reflection by orthogonality of those axes.
    matrix = x[-4:].reshape(2, 2)
    size = np.linalg.norm(matrix, 2)
    inc = np.degrees(np.arccos(np.clip(-np.linalg.det(matrix) / size**2, -1, 1)))
    val, vec = np.linalg.eigh(size**2 * np.eye(2) - matrix @ matrix.T)
    z = vec[:, -1] * np.sqrt(val[-1])
    return size, inc, z


def depth(x, t):
    return plane(t, *x[:3]) @ shape(x)[2] / x[7] * AU / C


def run(folder):
    data = table("astrometry", DERIVED)
    events = table("events", DERIVED)
    report, dots = [], []
    for tic, o in targets().iterrows():
        d = data[data.tic == tic]
        for name, train in [
            ("all", np.ones(len(d), bool)),
            ("first_year_out", d.days >= d.days.min() + 365.25),
            ("last_year_out", d.days <= d.days.max() - 365.25),
        ]:
            base, p0, fit = estimate(d[train])
            test = d if name == "all" else d[~train]
            h = basis(test)
            y = test.al_mas.to_numpy()
            pred = trajectory(h, test.days.to_numpy(), fit[:3]) @ fit[3:]
            size, inc, _ = shape(fit)
            entry = dict(
                tic=tic,
                fit=name,
                train=sum(train),
                evaluated=len(y),
                initial_days=p0,
                period_days=fit[0],
                ecc=fit[1],
                photo_mas=size,
                inc_deg=inc,
                parallax=fit[7],
                baseline_rms_mas=rms(y - h @ base),
                orbit_rms_mas=rms(y - pred),
            )
            if name == "all":
                for row, obs, predicted, drift in zip(
                    d.itertuples(), y, pred, h @ fit[3:8], strict=True
                ):
                    dots.append(
                        dict(
                            tic=tic,
                            tcb_days=row.days,
                            angle_rad=row.angle_rad,
                            observed_mas=obs,
                            drift_mas=drift,
                            model_mas=predicted,
                        )
                    )
                if tic in PRIMARY:
                    s = summaries(events, tic)
                    n = s.cycle.to_numpy()
                    z = depth(fit, gaia_days(o.epoch_btjd + n * o.inner_days))
                    from .timing import groups, validate

                    residuals = validate(
                        np.column_stack([np.ones(len(n)), n, z]), s.offset.to_numpy(), groups(o, n)
                    )
                    entry["timing_rms_s"] = rms(residuals)
            report.append(entry)
        print(
            tic,
            "catalogue period",
            round(o.period, 2),
            "refit",
            round(report[-3]["period_days"], 3),
            flush=True,
        )
    write_csv(pd.DataFrame(report), folder / "astrometry.csv")
    write_csv(pd.DataFrame(dots), folder / "along-scan.csv")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--prepare", action="store_true")
    parser.add_argument("--out", type=Path, default=RESULTS)
    args = parser.parse_args()
    if args.prepare:
        prepare()
    else:
        run(args.out)
