"""Compare broad-band fluxes and geometric radii using a grid of stellar surface spectra."""

import argparse
from pathlib import Path

import numpy as np
import pandas as pd
from astropy import constants as const
from astropy.io import fits

from .core import DERIVED, RESULTS, table, targets, write_csv
from .hi_archive import save_arrays
from .hi_fetch import TIC
from .hi_mrs_models import resources, validate
from .hi_other import OLDER
from .hi_sed_data import resources as extra

EDGES = np.arange(330.0, 2440.1, 0.5)
WAVE = 0.5 * (EDGES[1:] + EDGES[:-1])
OPTICAL = np.arange(400, 1000, 50)
ZERO = {"J": 3.129e-12, "H": 1.133e-12, "Ks": 4.283e-13}  # 2MASS W m^-2 nm^-1
COLOUR = ["K2", "TESS", "TESS_photon", "blue", "red", "rvs"]


def bins_from_models(specs):
    result = {}
    wave = None
    for key, _, pars in specs:
        dest = OLDER / f"phx-{key}.fits"
        validate(dest.read_bytes(), pars)
        if pars is None:
            wave = fits.getdata(dest).astype(float) * 0.1
            continue
        if wave is None or fits.getheader(dest)["BUNIT"] != "erg/s/cm^2/cm":
            raise ValueError("Unexpected PHOENIX units")
        surface = fits.getdata(dest).astype(float) * 1.0e-10
        # 1 erg s^-1 cm^-2 cm^-1 is 1e-10 W m^-2 nm^-1.
        integrated = np.r_[0.0, np.cumsum(0.5 * np.diff(wave) * (surface[1:] + surface[:-1]))]
        check = integrated[-1] / (const.sigma_sb.value * pars[0] ** 4)
        if not 0.93 < check < 1.03:
            raise ValueError(("Surface flux normalization", key, check))
        result[key] = np.diff(np.interp(EDGES, wave, integrated)) / np.diff(EDGES)
        result[f"params_{key}"] = np.array([*pars, check])
    return result


def prepare():
    result = bins_from_models([*resources(), *extra()])
    save_arrays(DERIVED / "hi-sed-templates.npz", **result)


def attenuation(wave, ebv, rv=3.1):
    """Optical and IR parts of the CCM89 reddening law."""
    x = 1000.0 / np.asarray(wave)
    if np.any((x < 0.3) | (x > 3.3)):
        raise ValueError("IR and optical wavelengths only")
    y = x - 1.82
    a = np.where(
        x < 1.1,
        0.574 * x**1.61,
        np.polyval([0.32999, -0.77530, 0.01979, 0.72085, -0.02427, -0.50447, 0.17699, 1], y),
    )
    b = np.where(
        x < 1.1,
        -0.527 * x**1.61,
        np.polyval([-2.09002, 5.30260, -0.62251, -5.38434, 1.07233, 2.28305, 1.41338, 0], y),
    )
    return 10 ** (-0.4 * ebv * (rv * a + b))


def observed():
    xp = table("hi-sed-xp", DERIVED)
    mass = table("hi-sed-infrared", DERIVED).iloc[0]
    values = {}
    for start in OPTICAL:
        sel = xp[(xp.wave_nm >= start) & (xp.wave_nm <= start + 50)]
        if len(sel) != 26:
            raise ValueError("XP grid")
        values["g" + str(start)] = np.trapezoid(sel.flux, sel.wave_nm) / 50
    for label, zero in ZERO.items():
        values[label] = zero * 10 ** (-0.4 * mass[label[0].lower() + "_m"])
    return values


def weights():
    data = table("hi-sed-response", DERIVED)
    out = {}
    for band, curve in data.groupby("band"):
        vals = np.interp(WAVE, curve.wave_nm, curve.response, left=0, right=0)
        detector = curve.detector.unique().item()
        out[band] = vals * WAVE**detector
        if band == "TESS":
            out["TESS_photon"] = vals * WAVE
    for start in OPTICAL:
        out["g" + str(start)] = ((WAVE > start) & (WAVE < start + 50)).astype(float)
    for key, lo, hi in [("blue", 495, 535), ("red", 638, 675), ("rvs", 846.5, 869.5)]:
        out[key] = ((WAVE > lo) & (WAVE < hi)).astype(float)
    return {k: v / v.sum() for k, v in out.items()}


def surface():
    # Table at the Gaia orbital distance for a surface of one solar radius.
    parallax = targets().loc[TIC].parallax
    scale = (const.R_sun.value * parallax * 1.0e-3 / const.pc.value) ** 2
    ebv = table("hi-sed-infrared", DERIVED).ebv_map.item()
    weights_by_name = weights()
    rows = []
    with np.load(DERIVED / "hi-sed-templates.npz") as z:
        for e in [0.0, ebv * 0.5, ebv]:
            trans = attenuation(WAVE, e)
            for key in z.files:
                if key.startswith("params"):
                    continue
                t, g, metal, bol = z["params_" + key]
                f = z[key] * trans * scale
                rows.append(
                    dict(
                        key=key,
                        ebv=e,
                        t=t,
                        g=g,
                        metal=metal,
                        bol_ratio=bol,
                        **{k: float(v @ f) for k, v in weights_by_name.items()},
                    )
                )
    return pd.DataFrame(rows)


def fit_radius(flux, unit, extra=0.0):
    """Equal weight per log-flux bin. No independence assumption or chi-square."""
    if np.any(flux <= extra):
        raise ValueError("Additional light exceeds the observation")
    area = np.exp(np.mean(np.log((flux - extra) / unit)))
    ratio = (area * unit + extra) / flux
    return np.sqrt(area), 100 * np.sqrt(np.mean(np.log(ratio) ** 2)), 100 * (ratio - 1)


def radii(surf):
    flux = observed()
    labels = list(flux)
    y = np.array(list(flux.values()))
    for (z, e), part in surf.groupby(["metal", "ebv"]):
        t2 = part[part.t == 3800].iloc[0]
        for _, s in part[part.g == 4.0].iterrows():
            unit = s[labels].to_numpy(float)
            for radius in [0.0, 0.5, 0.65]:
                extra = t2[labels].to_numpy(float) * radius**2
                r, scatter, err = fit_radius(y, unit, extra)
                yield dict(
                    key=s.key,
                    metal=z,
                    ebv=e,
                    t=s.t,
                    companion=radius,
                    primary=r,
                    rms_pct=scatter,
                    gaia=np.sqrt(np.mean((y[:-3] - extra[:-3]) / unit[:-3])),
                    infrared=np.sqrt(np.mean((y[-3:] - extra[-3:]) / unit[-3:])),
                    ks=np.sqrt((y[-1] - extra[-1]) / unit[-1]),
                    **dict(zip(labels, err, strict=True)),
                )


def run(out):
    surf = surface()
    models = pd.DataFrame(radii(surf))
    best = models.loc[models.groupby(["metal", "ebv", "companion"]).rms_pct.idxmin()]
    print("Grid flux checks", surf.bol_ratio.min(), surf.bol_ratio.max())
    print(best.iloc[:, :10].round(4).to_string(index=False))
    print(models.query("t==5700 and companion==.5").iloc[:, :10].round(4).to_string(index=False))
    write_csv(surf, out / "hi-sed-surface.csv")
    write_csv(models, out / "hi-sed-radii.csv")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--prepare", action="store_true")
    p.add_argument("--out", type=Path, default=RESULTS)
    args = p.parse_args()
    if args.prepare:
        prepare()
    else:
        run(args.out)
