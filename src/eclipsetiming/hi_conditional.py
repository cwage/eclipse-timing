"""Conditional checks linking inclination, orbital speeds, surface flux and disk sizes."""

import argparse
from pathlib import Path

import numpy as np
import pandas as pd
from astropy import constants as const

from .core import DAY, DERIVED, RESULTS, table, targets, write_csv
from .hi_fetch import TIC
from .hi_history import models, parameters
from .hi_sed import COLOUR, fit_radius, observed

RSUN = const.R_sun.to_value("km")
GM = const.GM_sun.to_value("km3 / s2")


def binary(period, k1, k2, inc):
    """Circular Newtonian orbit, assuming the velocities trace centres of mass."""
    sini = np.sin(np.deg2rad(inc))
    v = (k1 + k2) / sini
    scale = period * v / (2 * np.pi)
    total = scale * v**2 / GM
    q = k1 / k2
    return dict(
        m1=total / (1 + q), m2=q * total / (1 + q), a=scale / RSUN, projected=scale * sini / RSUN, q=q
    )


def radii(k, primary, surf, flux):
    names = list(flux)
    x = primary[names].to_numpy(float)
    y = surf[names].to_numpy(float)
    z = x + k * k * y
    r, scatter, _ = fit_radius(np.array(list(flux.values())), z)
    return r, scatter


def contrast(surf, k, primary, secondary, flux):
    a = surf.loc[primary]
    b = surf.loc[secondary]
    r, scatter = radii(k, a, b, flux)
    row = dict(t1=a.t, t2=b.t, metal=a.metal, ebv=a.ebv, k=k, R1=r, R2=r * k, scatter_pct=scatter)
    for band in COLOUR:
        ratio = b[band] / a[band]
        row[band] = ratio
        row[band + "_light_pct"] = 100 * k * k * ratio / (1 + k * k * ratio)
    return row


def examples(klist):
    surf = table("hi-sed-surface", RESULTS)
    flux = observed()
    for _, p in surf.groupby(["metal", "ebv"]):
        for k in klist:
            for primary in p.index[p.g == 4.0]:
                for secondary in p.index[p.t <= 4200]:
                    yield contrast(surf, k, primary, secondary, flux)


def conditional(o, shape):
    period = o.inner_days * DAY
    pars, _ = parameters(o, models(o))
    k1 = pars.loc[pars.model == "pipeline", "gaia_amplitude"].item()
    for g in shape.itertuples():
        for k2 in (122.5, 140.0, 147.5, 155.0, 167.5):
            orbital = binary(period, k1, k2, g.inclination)
            r1 = g.r1_a * orbital["projected"]
            s = np.sin(np.deg2rad(g.inclination))
            yield dict(
                visit=g.visit,
                k=g.k,
                rms_pct=g.rms_pct,
                k1=k1,
                k2=k2,
                inc=g.inclination,
                **orbital,
                r1=r1,
                r2=r1 * g.k,
                sync_kms=2 * np.pi * r1 * RSUN * s / period,
            )


def prediction(o, shape, pairs):
    period = o.inner_days * DAY
    par, _ = parameters(o, models(o))
    k1 = par.loc[par.model == "pipeline", "gaia_amplitude"].item()
    # For each radius ratio, surface composition, secondary and dust column
    # choose T1 from the 15 flux bins only. Then compare eclipse observables.
    groups = ["metal", "ebv", "k", "t2"]
    best = pairs.loc[pairs.groupby(groups).scatter_pct.idxmin()]
    parallax = table("hi-sed-source", DERIVED).parallax.item()
    for g in shape.itertuples():
        sel = best[best.k == g.k]
        sini = np.sin(np.deg2rad(g.inclination))
        band = "TESS" if g.visit.startswith("S") else "K2"
        for row in sel.to_dict("records"):
            r = row["R1"]
            kk = r * RSUN * 2 * np.pi / (period * g.r1_a)
            yield dict(
                visit=g.visit,
                **row,
                inc=g.inclination,
                relative=g.r1_a,
                observed_ratio=g.intensity,
                expected_ratio=row[band],
                difference=row[band] - g.intensity,
                k1=k1,
                k2_from_flux=kk - k1,
                older_parallax_radius=r * o.parallax / parallax,
                sync_kms=2 * np.pi * r * RSUN * sini / period,
            )


def run(out):
    o = targets().loc[TIC]
    fits = table("hi-shape-models", RESULTS)
    shape = fits[fits.ratio_input.notna()]
    pairs = pd.DataFrame(examples(shape.k.unique()))
    models = pd.DataFrame(conditional(o, shape))
    pred = pd.DataFrame(prediction(o, shape, pairs))
    sel = pred.query("k==.35 and t2==3800 and metal==0 and ebv>0.01 and ebv<0.02")
    print(
        sel[
            [
                "visit",
                "t1",
                "R1",
                "R2",
                "inc",
                "observed_ratio",
                "expected_ratio",
                "k2_from_flux",
                "sync_kms",
                "blue_light_pct",
                "red_light_pct",
                "rvs_light_pct",
            ]
        ]
        .round(3)
        .to_string(index=False)
    )
    print(models.query("visit=='S45' and k==.35").round(4).to_string(index=False))
    print(
        pred.query("k==.35")
        .groupby("t2")[["R1", "sync_kms", "k2_from_flux"]]
        .agg(["min", "max"])
        .round(3)
    )
    write_csv(pairs, out / "hi-colour-models.csv")
    write_csv(models, out / "hi-orbital-examples.csv")
    write_csv(pred, out / "hi-flux-geometry.csv")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out", type=Path, default=RESULTS)
    run(p.parse_args().out)
