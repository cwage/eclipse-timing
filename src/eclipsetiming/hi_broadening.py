"""Estimate excess line width relative to other LAMOST stars on the same fibres' plate."""

import argparse
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.optimize import least_squares
from scipy.signal import fftconvolve

from .core import DERIVED, RESULTS, C, table, write_csv
from .hi_mrs_models import STEP
from .hi_mrs_profile import kernel, used
from .hi_mrs_relative import BLOCKS, get_spectra, smooth_signal
from .hi_mrs_response import reference_set


def rest(rv, raw, arm):
    limits = BLOCKS[arm]
    lo, hi = C * np.log([limits[0] - 10, limits[-1] + 60])
    x = np.arange(lo, hi, STEP)
    samples = []
    for row in rv.itertuples():
        t, y, _ = smooth_signal(raw[f"{arm}{row.lmjm}"])
        if t[0] >= lo or t[-1] <= hi:
            raise ValueError("Wavelength mismatch")
        samples.append(np.interp(x + row.rv_lasp1, t, y))
    return x, np.median(samples, axis=0)


def width(star, arm, spec, rv, limb=0.6, exclude=False):
    x, y, ok = smooth_signal(star)
    valid = used(star, arm) & ok
    if exclude:
        valid &= (star[0] < 5150) | (star[0] >= 5200)
    x = x[valid]
    flux = y[valid]
    grid, signal = spec

    def vector(p):
        v, w, s = p
        trial = fftconvolve(signal, kernel(w, limb), mode="same")
        return np.interp(x - v, grid, trial) * s

    fit = least_squares(
        lambda p: vector(p) - flux,
        [rv, 55.0, 1.0],
        bounds=([rv - 35.0, 1.0, 0.1], [rv + 35.0, 140.0, 4.0]),
        x_scale="jac",
        diff_step=0.0002,
    )
    if not fit.success:
        raise ValueError("Failed empirical reference fit")
    v, w, s = fit.x
    pred = vector(fit.x)
    return dict(
        shift=v,
        width=w,
        scale=s,
        rms_pct=100 * np.sqrt(np.mean((flux - pred) ** 2)),
        corr=np.corrcoef(flux, pred)[0, 1],
        limb=limb,
        excluded=exclude,
    )


def estimates():
    obs = table("hi-mrs-exposures", RESULTS)
    data = get_spectra()
    refs = reference_set(table("hi-mrs-field", DERIVED))
    info = table("hi-mrs-lasp", DERIVED).groupby("fiberid").median()
    for fibre, velocities, arrays in refs:
        temp = info.loc[fibre, "teff_lasp"]
        gravity = info.loc[fibre, "logg_lasp"]
        ref_vsini = info.loc[fibre, "vsini_lasp"]
        for arm in "BR":
            spec = rest(velocities, arrays, arm)
            opts = [(0.6, False)]
            if abs(temp - 5700) < 300 and gravity >= 3.75:
                opts.extend([(0.3, False), (0.9, False)])
                if arm == "B":
                    opts.append((0.6, True))
            for limb, ex in opts:
                for row in obs.itertuples():
                    result = width(data[f"{arm}{row.lmjm}"], arm, spec, row.rv_lasp1, limb, ex)
                    yield dict(
                        obsid=row.obsid,
                        lmjm=row.lmjm,
                        fibre=fibre,
                        temp=temp,
                        logg=gravity,
                        ref_vsini=ref_vsini,
                        arm=arm,
                        **result,
                    )


def run(out):
    a = pd.DataFrame(estimates())
    main = a[(a.limb == 0.6) & ~a.excluded]
    print(
        main.groupby(["fibre", "arm"])[["temp", "ref_vsini", "width", "rms_pct", "corr"]]
        .median()
        .round(3)
    )
    print(
        a[a.fibre == 141]
        .groupby(["arm", "limb", "excluded"])
        .width.agg(["min", "median", "max"])
        .round(3)
    )
    write_csv(a, out / "hi-mrs-broadening.csv")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out", type=Path, default=RESULTS)
    run(p.parse_args().out)
