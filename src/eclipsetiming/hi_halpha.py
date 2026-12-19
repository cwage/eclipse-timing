"""Track changes within the broad H-alpha line independently of the absorption fit."""

import argparse
from pathlib import Path

import numpy as np
import pandas as pd

from .core import DERIVED, RESULTS, C, table, write_csv
from .hi_mrs_response import adjusted, reference_set
from .hi_mrs_search import context, get_spectra, nights, velocity_grid
from .hi_rvs_search import PREDICTION

HA = 6564.614
SIGMA = 35.0
STEP = 5.0
V = np.arange(-450, 450 + STEP / 2, STEP)
K = np.arange(-350.0, 351.0, 2.5)
LAG = np.arange(-360.0, 361.0, 2.5)


def profiles(obs, data, line=HA, align="rv_lasp1", side=(700, 1200)):
    """Normalize straight lines fitted to the two wings in each stellar frame."""
    v = np.arange(-side[1], side[1] + STEP * 0.5, STEP)
    wing = abs(v) >= side[0]
    arrays = []
    details = []
    for row in obs.itertuples():
        w, f, iv, bad = data[f"R{row.lmjm}"]
        ok = (iv > 0) & (bad == 0)
        vel = C * np.log(w / line) - getattr(row, align)
        if vel[ok].min() > v[0] or vel[ok].max() < v[-1]:
            raise ValueError("Outside the red band")
        y = np.interp(v, vel[ok], f[ok])
        cont = np.polyval(np.polyfit(v[wing], y[wing], 1), v)
        normalized = y / cont
        arrays.append(np.interp(V, v, normalized))
        core = abs(v) <= 350
        details.append(
            dict(
                lmjm=row.lmjm,
                obsid=row.obsid,
                minimum=normalized[core].min(),
                maximum=normalized[core].max(),
                centre=normalized[abs(v) <= 50].mean(),
                width_A=np.trapezoid(1 - normalized[core], dx=STEP) * line / C,
            )
        )
    return np.array(arrays), pd.DataFrame(details)


def basis(core=60.0, order=0):
    x = V / 450
    columns = [np.ones_like(x), x]
    if core:
        centre = np.exp(-0.5 * (V / core) ** 2)
        for j in range(order + 1):
            columns.append(centre * (V / core) ** j)
    return np.linalg.qr(np.column_stack(columns))[0]


def remove(y, q):
    return y - (y @ q) @ q.T


def projected(y, q):
    return remove(y - y.mean(axis=-2, keepdims=True), q)


def gaussian(centres, sigma=SIGMA):
    return np.exp(-0.5 * ((V - centres[..., None]) / sigma) ** 2)


def measure(y, models):
    denom = np.sum(models**2, axis=(-1, -2))
    numer = np.sum(models * y, axis=(-1, -2))
    return numer / np.sqrt(denom), numer / denom


def bank(obs, align="rv_lasp1", grid=K, sigma=SIGMA, offset=0.0):
    v = velocity_grid(obs, grid, offset) - obs[align].to_numpy()
    return nights(obs) @ gaussian(v, sigma)


def scan(obs, y, align="rv_lasp1", sigma=SIGMA, core=60.0, order=0, offset=0.0):
    q = basis(core, order)
    t = projected(bank(obs, align, K, sigma, offset), q)
    d = projected(nights(obs) @ y, q)
    s, a = measure(d, t)
    residual = d - a[:, None, None] * t
    return pd.DataFrame(
        dict(
            k=K,
            match=s,
            excess_pct=100 * a,
            rms_pct=100 * np.sqrt(np.mean(residual**2, axis=(1, 2))),
            raw_rms_pct=100 * np.sqrt(np.mean(d * d)),
        )
    )


def fixed_peak(curve):
    row = curve[curve.k == PREDICTION].iloc[0]
    top = curve.loc[curve.match.idxmax()]
    return dict(
        peak_k=top.k,
        peak=top.match,
        peak_pct=top.excess_pct,
        fixed=row.match,
        fixed_pct=row.excess_pct,
        before_pct=row.raw_rms_pct,
        after_pct=row.rms_pct,
    )


def peaks(obs, y, align="rv_lasp1", sigma=SIGMA, core=60.0, order=0):
    """For each exposure and visit, compare with the unweighted mean of the other visits."""
    avg = nights(obs) @ y
    theory = velocity_grid(obs, np.array([PREDICTION]))[0]
    anchor = obs[align].to_numpy()
    q = basis(core, order)
    lines = remove(gaussian(LAG, sigma), q)
    power = np.sum(lines**2, axis=1)
    for j, members in enumerate(nights(obs)):
        idx = np.flatnonzero(members)
        other = np.delete(avg, j, axis=0).mean(axis=0)
        for part in [idx] + [np.array([i]) for i in idx]:
            rv = anchor[part].mean()
            expected = theory[part].mean() - rv
            d = remove(y[part].mean(axis=0) - other, q)
            s = lines @ d / np.sqrt(power)
            i = np.argmax(s)
            yield dict(
                obsid=obs.obsid.iloc[idx[0]],
                lmjm=obs.lmjm.iloc[part[0]] if len(part) == 1 else 0,
                n=len(part),
                primary=rv,
                expected=expected,
                lag=LAG[i],
                velocity=LAG[i] + rv,
                expected_velocity=expected + rv,
                error=LAG[i] - expected,
                score=s[i],
                pct=100 * s[i] / np.sqrt(power[i]),
                fixed=np.interp(expected, LAG, s),
            )


def inputs():
    obs = context()
    data = get_spectra()
    refs = list(reference_set(table("hi-mrs-field", DERIVED)))
    return obs, data, refs


def run(out):
    obs, data, refs = inputs()
    rows = []
    scans = []
    locs = []
    for label, values in [("native", data), ("field", adjusted(obs, data, refs))]:
        y, stats = profiles(obs, values)
        write_csv(stats, out / f"hi-halpha-{label}.csv")
        cases: list[tuple[str, dict]] = [
            ("main", {}),
            ("narrow", dict(sigma=22.0)),
            ("broad", dict(sigma=50.0)),
            ("plain", dict(core=0.0)),
            ("tight", dict(core=40.0)),
            ("loose", dict(core=90.0)),
            ("slope", dict(order=1)),
            ("shape", dict(order=2)),
            ("blue", dict(align="B")),
            ("red", dict(align="R")),
            ("catalogue", dict(align="rv_br1")),
            ("model", dict(align="helio_mean_kms")),
        ]
        for name, opt in cases:
            v = profiles(obs, values, align=opt["align"])[0] if "align" in opt else y
            frame = scan(obs, v, **opt)
            row = dict(data=label, method=name)
            rows.append(dict(**row, **fixed_peak(frame)))
            scans.append(frame.assign(**row))
            locs.extend([dict(**row, **entry) for entry in peaks(obs, v, **opt)])
    fits = pd.DataFrame(rows)
    found = pd.DataFrame(locs)
    print(fits.round(3).to_string(index=False))
    print(found.query("method=='main'").round(3).to_string(index=False))
    write_csv(pd.concat(scans, ignore_index=True), out / "hi-halpha-search.csv")
    write_csv(fits, out / "hi-halpha-sensitivity.csv")
    write_csv(found, out / "hi-halpha-locations.csv")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out", type=Path, default=RESULTS)
    run(p.parse_args().out)
