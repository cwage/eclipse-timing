"""Transfer the later H-alpha shape and candidate excess to a 2017 LAMOST spectrum."""

import argparse
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.ndimage import gaussian_filter1d

from .core import DERIVED, RESULTS, C, table, targets, write_csv
from .hi_fetch import TIC
from .hi_halpha import HA, SIGMA, STEP, adjusted, inputs, nights
from .hi_history import models, parameters
from .hi_mrs_search import velocity_grid
from .hi_rvs_search import PREDICTION

EXT = np.arange(-1200.0, 1201.0, STEP)
TRIAL = np.arange(-380.0, 381.0, 5.0)


def velocity():
    o = targets().loc[TIC]
    coef, _ = parameters(o, models(o))
    k1 = coef.loc[coef.model == "pipeline", "gaia_amplitude"].item()
    record = table("hi-lamost-test", RESULTS).query("model=='pipeline'").iloc[0]
    shared = record.average_kms - record.solar_kms + k1 * np.sin(2 * np.pi * record.phase)
    return shared + PREDICTION * np.sin(2 * np.pi * record.phase)


def mean_line(obs, data):
    lines = []
    for row in obs.itertuples():
        w, f, iv, q = data[f"R{row.lmjm}"]
        ok = (iv > 0) & (q == 0)
        v = C * np.log(w[ok] / HA) - row.rv_lasp1
        vals = np.interp(EXT, v, f[ok])
        keep = abs(EXT) >= 700
        ref = np.polyval(np.polyfit(EXT[keep], vals[keep], 1), EXT)
        lines.append(vals / ref)
    centre = velocity_grid(obs, np.array([PREDICTION]))[0] - obs.rv_lasp1.to_numpy()
    line = np.exp(-0.5 * ((EXT - centre[:, None]) / SIGMA) ** 2)
    g = nights(obs)
    return (g @ lines).mean(axis=0), (g @ line).mean(axis=0)


def original():
    a = table("hi-lamost-spectrum", DERIVED)
    good = (a.ivar > 0) & (a.and_mask == 0) & (a.or_mask == 0)
    v = C * np.log(a.vacuum_nm.to_numpy() * 10 / HA)
    keep = good & (abs(v) < 1400)
    return v[keep], a.flux[keep].to_numpy(), a.ivar[keep].to_numpy()


def spread(r):
    return C / np.sqrt(8 * np.log(2)) * np.sqrt(r**-2 - 7500.0**-2)


def test(raw, source, rv, position, amplitude, r=1800.0, order=0, subtract=True):
    v, y, ivar = raw
    base, mean_extra = source
    x = v - rv
    far = (abs(x) >= 700) & (abs(x) <= 1200)
    use = abs(x) < 450
    cont = np.polyval(np.polyfit(x[far], y[far], 1), x[use])
    obs = y[use] / cont
    weight = np.sqrt(ivar[use]) * cont
    t = x[use]
    std = spread(r)
    primary = base - amplitude * mean_extra if subtract else base
    shifted = gaussian_filter1d(primary, std / STEP)
    template = np.interp(t, EXT, shifted)
    width = np.sqrt(SIGMA**2 + std**2)
    lag = position - rv
    centres = np.r_[lag, TRIAL]
    extra = np.exp(-0.5 * ((t - centres[:, None]) / width) ** 2) * SIGMA / width
    # Constant, continuum slope and a smooth change in the central depth.
    cols = [np.ones_like(t), t / 450]
    if order >= 0:
        shape = np.exp(-0.5 * (t / np.sqrt(60.0**2 + std**2)) ** 2)
        for k in range(order + 1):
            cols.append(shape * (t / 100) ** k)
    design = np.column_stack(cols)
    q, _ = np.linalg.qr(design * weight[:, None])

    def residual(a):
        w = a * weight
        return w - w @ q @ q.T

    diff = residual(obs - template)
    signal = residual(extra)
    m = signal @ diff / np.linalg.norm(signal, axis=1)
    strength = m / np.linalg.norm(signal, axis=1)
    peak = 1 + np.argmax(m[1:])

    def rms(a):
        return np.sqrt(np.mean((a / weight) ** 2)) * 100

    pred = signal[0] * amplitude
    stats = dict(
        primary=rv,
        secondary=position,
        expected_lag=lag,
        resolution=r,
        order=order,
        subtract=subtract,
        samples=len(t),
        assumed_pct=amplitude * 100,
        expected_pct=strength[0] * 100,
        score=m[0],
        peak_lag=centres[peak],
        peak_pct=strength[peak] * 100,
        peak_score=m[peak],
        rms0_pct=rms(diff),
        rms1_pct=rms(diff - pred),
        rms_free_pct=rms(diff - signal[0] * strength[0]),
        nominal_noise_pct=100 * np.median(1 / weight),
    )
    points = pd.DataFrame(
        dict(
            velocity=v[use],
            lag=t,
            observed=obs,
            noise=1 / weight,
            primary=obs - diff / weight,
            plus=obs - (diff - pred) / weight,
            excess=(diff / weight),
        )
    )
    return stats, points


def run(out):
    obs, data, refs = inputs()
    raw = original()
    predicted = velocity()
    origin = table("hi-lamost", DERIVED).iloc[0]
    rows = []
    fitted = table("hi-halpha-sensitivity", RESULTS)
    for name, values in [("native", data), ("field", adjusted(obs, data, refs))]:
        amp = fitted[(fitted.data == name) & (fitted.method == "main")].fixed_pct.item() / 100
        source = mean_line(obs, values)
        for res in (1800.0, 1500.0, 1650.0, 1950.0, 2100.0):
            for offset in [0.0, -5.0, 5.0, -10.0, 10.0]:
                for order in (0, -1, 1, 2):
                    for subtract in [True, False]:
                        result, points = test(
                            raw, source, origin.rv + offset, predicted, amp, res, order, subtract
                        )
                        if res == 1800.0 and offset == 0 and order == 0 and subtract:
                            write_csv(points, out / f"hi-halpha-lrs-{name}.csv")
                        rows.append(dict(data=name, offset=offset, **result))
    df = pd.DataFrame(rows)
    print(df.query("resolution==1800 and offset==0 and subtract").round(3).to_string(index=False))
    write_csv(df, out / "hi-halpha-lrs.csv")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out", type=Path, default=RESULTS)
    run(p.parse_args().out)
