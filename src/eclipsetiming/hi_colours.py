"""Compare observed fluxes with reddened PHOENIX surfaces at the orbital distance."""

import argparse
from functools import lru_cache
from pathlib import Path

import numpy as np
import pandas as pd
from astropy import constants as const

from .core import DERIVED, RESULTS, table, targets, write_csv
from .hi_photosphere import library
from .hi_sed import OPTICAL, WAVE, ZERO, attenuation, weights

LABELS = [*[f"g{n}" for n in OPTICAL], *ZERO]
BANDS = LABELS + ["G", "bp", "rp", "TESS", "TESS_photon", "rvs"]
N = len(LABELS)
LAWS = ["zgr", "ccm2.8", "ccm3.1", "ccm4.0"]
EGRID = np.arange(161) * 0.005


def observed(tic):
    data = table("hi-colour-xp", DERIVED)
    xp = data.loc[data.tic == tic]
    mass = table("hi-colour-sources", DERIVED).set_index("tic").loc[tic]
    values = []
    for start in OPTICAL:
        q = xp.loc[(xp.wave_nm >= start) & (xp.wave_nm <= start + 50)]
        if not np.array_equal(q.wave_nm, np.arange(start, start + 51, 2)):
            raise ValueError("Missing XP sampling")
        values.append(np.trapezoid(q.flux, q.wave_nm) / 50.0)
    for band, zero in ZERO.items():
        values.append(zero * 10 ** (-0.4 * mass[band[0].lower() + "_m"]))
    flux = np.array(values)
    if np.any(~np.isfinite(flux)) or np.any(flux <= 0):
        raise ValueError("Missing flux")
    return flux


def factor(parallax):
    """Squared angular radius of one solar radius at distance implied by parallax in mas."""
    return (const.R_sun.value * parallax * 1.0e-3 / const.pc.value) ** 2


@lru_cache(maxsize=1)
def bandpasses():
    w = weights()
    data = pd.concat([table("hi-g-band", DERIVED).assign(band="G"), table("hi-bprp-band", DERIVED)])
    for label, d in data.groupby("band"):
        if d.detector.unique().item() != 1:
            raise ValueError("Gaia detector response")
        proj = WAVE * np.interp(WAVE, d.wave_nm, d.response, left=0, right=0)
        w[label] = proj / proj.sum()
    return np.stack([w[k] for k in BANDS])


@lru_cache(maxsize=1)
def law_table():
    curve = table("hi-dust-law", DERIVED)
    return curve.wave_nm.to_numpy(), curve.mag_per_e.to_numpy()


def coefficients(law):
    """Extinction in magnitudes per E. Anchor alternatives to the same attenuation at 550 nm."""
    w, k = law_table()
    k550 = np.interp(550, w, k)
    if law == "zgr":
        value = np.interp(WAVE, w, k)
        # The curve stops at 392 nm on the blue side. Continue using a matched CCM slope.
        blue = WAVE < w[0]
        value[blue] = k[0] * np.log(attenuation(WAVE[blue], 1.0)) / np.log(attenuation(w[0], 1.0))
        return value
    if law not in LAWS:
        raise ValueError(law)
    rv = float(law[3:])
    return k550 * np.log(attenuation(WAVE, 1.0, rv)) / np.log(attenuation(550, 1.0, rv))


@lru_cache(maxsize=1)
def atmospheres():
    keys = library()
    rows = [dict(t=t, g=g, metal=metal, key=k) for (t, g, metal), k in sorted(keys.items())]
    with np.load(DERIVED / "hi-hot-surfaces.npz", allow_pickle=False) as f:
        spec = np.stack([f[r["key"]] for r in rows])
    if spec.shape != (len(rows), len(WAVE)) or np.any(spec < 0):
        raise ValueError("Invalid flux grid")
    return pd.DataFrame(rows), spec


def integrated(e, law="zgr", sed=None):
    """Band means for the supplied E values. Shape (E, atmosphere, band)."""
    e = np.atleast_1d(e)
    if e.ndim != 1 or np.any(e < 0):
        raise ValueError("Expected a vector of nonnegative E")
    if sed is None:
        _, sed = atmospheres()
    w = bandpasses()
    trans = 10 ** (-0.4 * e[:, None] * coefficients(law))
    out = []
    for band, project in zip(BANDS, w, strict=True):
        use = project > 0
        weight = project[use]
        if band in ZERO and law == "zgr":
            # The published JHKs coefficients refer to the whole band.
            mag = law_table()[1][61 + list(ZERO).index(band)]
            data = 10 ** (-0.4 * mag * e[:, None]) * (sed[:, use] @ weight)
        else:
            data = (trans[:, use] * weight) @ sed[:, use].T
        out.append(data)
    return np.stack(out, axis=2)


def scale(observed_flux, unit):
    """Fit all log fluxes with one free log area per model."""
    log_ratio = np.log(unit / observed_flux)
    log_area = -np.mean(log_ratio, axis=-1)
    residual = log_ratio + log_area[..., None]
    return np.exp(0.5 * log_area), 100 * np.sqrt(np.mean(residual**2, axis=-1)), 100 * np.expm1(residual)


def statistics(x, prefix):
    a = np.asarray(x)
    if not np.isfinite(a).all() or not len(a):
        raise ValueError("No usable " + prefix)
    return {
        prefix + "_n": len(a),
        **{
            prefix + "_" + key: q
            for key, q in zip(["q16", "median", "q84"], np.quantile(a, [0.16, 0.50, 0.84]), strict=True)
        },
    }


def dust():
    profiles = table("hi-dust-profile", DERIVED)
    comparisons = table("hi-dust-comparison", DERIVED)
    zgr = table("hi-zgr", DERIVED)
    rows = []
    for tic, o in targets().iterrows():
        p = profiles[profiles.tic == tic]
        dpc = 1000 / o.parallax
        if dpc + 30 > p.pc.max() or dpc - 30 < p.pc.min():
            raise ValueError("Profile too short")
        q = comparisons[comparisons.tic == tic]
        # The far edge of the comparison shell can exceed the stored 580 pc.
        # Keep it in the field median and report map residual counts separately.
        field = zgr[
            (zgr.tic == tic)
            & zgr.good
            & ~zgr.target
            & (zgr.sep_deg <= 1.0)
            & (abs(zgr.distance_pc / dpc - 1) <= 0.15)
        ]
        both = q[q.similar]
        if set(both.source_id) != set(field.loc[field.distance_pc.between(69, p.pc.max()), "source_id"]):
            raise ValueError("Mismatch between comparison and map coverage")
        target = zgr[(zgr.tic == tic) & zgr.target].iloc[0]
        rows.append(
            dict(
                tic=tic,
                pc=dpc,
                **{
                    f"map_{label}": np.interp(dpc, p.pc, p[label]) for label in ("central", "q16", "q84")
                },
                **{
                    f"map_{label}": np.interp(dpc + dp, p.pc, p.central)
                    for label, dp in [("m30", -30), ("m10", -10), ("p10", 10), ("p30", 30)]
                },
                **statistics(q.loc[q.near, "Ext"], "near"),
                **statistics(field.Ext, "field"),
                **statistics(both.Ext - both.map_e, "offset"),
                closest_deg=field.sep_deg.min(),
                published_e=target.Ext,
                published_quality=target.Quality,
                published_teff=target.Teff * 1000,
                published_conf=target.ConfTeff,
            )
        )
    return pd.DataFrame(rows)


def cases(d):
    return {
        "none": 0.0,
        "map": d.map_central,
        "map+near": d.map_central + d.near_median,
        "map_lo": d.map_q16,
        "map_hi": d.map_q84,
        "field": d.field_median,
        "field_lo": d.field_q16,
        "field_hi": d.field_q84,
        "published": d.published_e,
    }


def singles(d, parallax, law):
    mod, _ = atmospheres()
    known = cases(d)
    e = np.r_[EGRID, list(known.values())]
    unit = integrated(e, law)[:, :, :N] * factor(parallax)
    flux = observed(d.tic)
    r, s, res = scale(flux, unit)
    for z, subset in mod.groupby("metal"):
        idx = subset.index.to_numpy()
        for j, method in enumerate(["free", *known]):
            if j == 0:
                p, m = np.unravel_index(np.argmin(s[: len(EGRID), idx]), (len(EGRID), len(idx)))
                i = int(p)
                b = idx[m]
            else:
                i = len(EGRID) + j - 1
                b = idx[np.argmin(s[i, idx])]
            model = mod.loc[b]
            yield dict(
                tic=d.tic,
                method=method,
                law=law,
                metal=z,
                e=e[i],
                t=model.t,
                g=model.g,
                key=model.key,
                r_sun=r[i, b],
                rms_pct=s[i, b],
                peak_pct=np.max(abs(res[i, b])),
                **dict(zip(LABELS, res[i, b], strict=True)),
            )


def run(out):
    d = dust()
    q = targets()
    fits = pd.DataFrame(
        [
            row
            for obj in d.itertuples()
            for law in LAWS
            for row in singles(obj, q.loc[obj.tic].parallax, law)
        ]
    )
    print(
        d[
            [
                "tic",
                "pc",
                "map_central",
                "map_q16",
                "map_q84",
                "near_median",
                "field_median",
                "offset_median",
            ]
        ]
        .round(4)
        .to_string(index=False)
    )
    print(
        fits[(fits.law == "zgr") & (fits.metal == 0) & fits.method.isin(["map", "field", "free"])][
            ["tic", "method", "e", "t", "r_sun", "rms_pct"]
        ]
        .round(4)
        .to_string(index=False)
    )
    write_csv(d, out / "hi-dust.csv")
    write_csv(fits, out / "hi-colours.csv")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out", type=Path, default=RESULTS)
    run(p.parse_args().out)
