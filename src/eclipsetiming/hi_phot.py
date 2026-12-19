"""Two differential HI-1 flux estimates. No periods, eclipse times or phases enter here."""

import argparse
import warnings

import numpy as np
import pandas as pd
from scipy.ndimage import median_filter
from scipy.special import ndtr

from .core import write_csv
from .hi_patches import STARS, WORK, Patches, U, V

# Photometric reference stars chosen on geometry and brightness.
# Exclude the closest pair to avoid training a profile on the target's light.
CAL = [3, 4, 5, 6, 7]
NEAR = [1, 2]
MEASURE = [0, 1, 2, 7, 8, 9, 10, 11, 12]


def med(a, axis=None):
    with warnings.catch_warnings():
        warnings.filterwarnings("ignore", "All-NaN slice")
        return np.nanmedian(a, axis=axis)


def mad(a, axis=None):
    if axis is None:
        return 1.4826 * med(abs(a - med(a)))
    return 1.4826 * med(abs(a - np.expand_dims(med(a, axis), axis=axis)), axis=axis)


def smooth(values, window, default=0.0):
    good = np.flatnonzero(np.isfinite(values))
    if len(good) < 2:
        return np.full_like(values, default)
    filled = np.interp(np.arange(len(values)), good, values[good])
    return median_filter(filled, size=window, mode="nearest")


def recentre(p):
    """Smoothly correct the difference between peak matching and the centroid of bright stars."""
    sl = slice(2, 7)
    f = p.sub[:, CAL].astype(float)
    outside = np.maximum(abs(U), abs(V)) >= 3
    level = med(f[:, :, outside], 2)
    z = f[:, :, sl, sl] - level[:, :, None, None]
    total = z.sum((2, 3))
    keep = (total > 0.65 * med(total, 0)) & (total < 1.35 * med(total, 0))
    delta = []
    for axis, grid in enumerate((U, V)):
        centre = np.sum(grid[sl, sl] * z, axis=(2, 3)) / np.where(keep, total, np.nan)
        err = centre - p.rel[:, CAL, axis]
        delta.append(smooth(med(np.where(abs(err) < 0.7, err, np.nan), 1), 19))
    return np.column_stack(delta)


def grid(p):
    offset = recentre(p)
    rel = p.rel + offset[:, None, :]
    x = U - rel[:, :, 0, None, None]
    y = V - rel[:, :, 1, None, None]
    return x, y, offset


def profile_basis(x, y, pos):
    """Smooth subpixel response plus its variation along the detector."""
    # Gaussian-weighted low-order polynomials and a broader wing.
    u, v = x / 0.55, y / 0.52
    base = np.exp(-0.5 * (u * u + v * v))
    terms = [base * (0.5 * u) ** i * (0.5 * v) ** (k - i) for k in range(7) for i in range(k + 1)]
    wing = np.exp(-0.5 * (x * x + y * y) / 1.25**2)
    terms.extend([wing, wing * x, wing * y])
    return np.column_stack([*terms, *(t * pos for t in terms[:15]), *(t * pos**2 for t in terms[:6])])


def train(p, x, y):
    """Fit single-star profiles from other field stars in this crossing."""
    z = p.sub[:, CAL].astype(float)
    u, v = x[:, CAL], y[:, CAL]
    outside = np.maximum(abs(U), abs(V)) >= 3
    z -= med(z[:, :, outside], axis=2)[:, :, None, None]
    total = z[:, :, 2:7, 2:7].sum((2, 3))
    m = med(total, axis=0)
    stable = (total > 0.80 * m) & (total < 1.20 * m) & (total > 13000)
    power = np.divide(z, np.where(stable, total, np.nan)[:, :, None, None])
    ix = np.isfinite(power) & (u * u + v * v < 3.2**2)
    pos = np.broadcast_to((p.xy[:, CAL, 0, None, None] - 512) / 512, u.shape)
    mat = profile_basis(u[ix], v[ix], pos[ix])
    data = power[ix]
    if len(data) < 4000:
        raise ValueError("Insufficient stellar profiles")
    weight = np.ones(len(data))
    for _ in range(4):
        weighted = mat.T * weight
        fit = np.linalg.solve(weighted @ mat + np.eye(mat.shape[1]) * 1e-6, weighted @ data)
        residual = data - mat @ fit
        weight = np.minimum(1.0, (0.002 + 0.075 * abs(mat @ fit)) / np.maximum(abs(residual), 1e-8))
    return fit


def response(x, y, position, model):
    use = x * x + y * y < 3.15**2
    out = np.zeros_like(x)
    if model is None:

        def fraction(delta, width):
            return ndtr((delta + 0.5) / width) - ndtr((delta - 0.5) / width)

        return fraction(x, 0.53) * fraction(y, 0.45)
    pos = np.broadcast_to((position[:, None, None] - 512) / 512, x.shape)
    basis = profile_basis(x[use], y[use], pos[use])
    out[use] = np.maximum(basis @ model, 0)
    return out


def circles(x, y):
    """Fractional area of a 1.4 pixel aperture by 10 × 10 midpoint quadrature."""
    total = np.zeros_like(x)
    steps = (np.arange(10) + 0.5) / 10 - 0.5
    for u in steps:
        for v in steps:
            total += (x + u) ** 2 + (y + v) ** 2 <= 1.4**2
    return total / 100


def measure(p, x, y, model, s):
    z = p.sub[:, s].astype(float)
    u, v = x[:, s], y[:, s]
    r2 = u * u + v * v
    usable = np.isfinite(z)
    nearsky = usable & (r2 > 2.35**2) & (r2 < 4.45**2)
    allowed = usable & (r2 < 4.45**2)
    raw = z.copy()
    if s == 0:
        # Sky and signal fit exclude the bright cores. Subtract an estimate
        # of each neighbour's remaining wings only for profile fitting.
        for j in NEAR:
            dx, dy = (p.xy[:, j] - p.xy[:, s]).T
            bx, by = u - dx[:, None, None], v - dy[:, None, None]
            away = bx * bx + by * by > 2.25**2
            nearsky &= away
            allowed &= away
            h = p.sub[:, j].astype(float)
            loc = med(h[:, np.maximum(abs(U), abs(V)) >= 3], 1)
            amp = np.sum(h[:, 2:7, 2:7] - loc[:, None, None], axis=(1, 2))
            z -= response(bx, by, p.xy[:, j, 0], model) * amp[:, None, None]
    # Local residual sky. Clip isolated spikes and other faint sources.
    sky = med(np.where(nearsky, z, np.nan), (1, 2))
    noise = mad(np.where(nearsky, z, np.nan), (1, 2))
    ap_sky = med(np.where(nearsky, raw, np.nan), (1, 2))
    profile = response(u, v, p.xy[:, s, 0], model)
    core = allowed & (r2 <= 2.25**2)
    is_sky = nearsky & (abs(z - sky[:, None, None]) <= 3 * np.maximum(noise[:, None, None], 30))
    fit = core | is_sky
    # Profile plus a constant. Reject an incomplete central aperture.
    n = fit.sum((1, 2))
    ok = (np.all(usable | (r2 >= 2.25**2), axis=(1, 2))) & (is_sky.sum((1, 2)) >= 8)
    profile = np.where(fit, profile, 0)
    weight = profile - np.where(
        fit, profile.sum((1, 2))[:, None, None] / np.maximum(n[:, None, None], 1), 0
    )
    norm = np.sum(profile * weight, (1, 2))
    norm = np.where(ok & (norm > 0.04), norm, np.nan)
    flux = np.sum(np.where(fit, z * weight, 0), (1, 2)) / norm
    ap = circles(u, v)
    aperture = np.sum(np.where(ap > 0, ap * (raw - ap_sky[:, None, None]), 0), (1, 2))
    aperture[~ok] = np.nan
    return dict(
        flux=flux, aperture=aperture, sky=sky, noise=noise, norm=norm, core_pixels=core.sum((1, 2))
    )


def extract(p, mode="fit"):
    x, y, correction = grid(p)
    model = train(p, x, y) if mode == "fit" else None
    rows = []
    for s in MEASURE:
        r = measure(p, x, y, model, s)
        rows.append(
            pd.DataFrame(
                dict(
                    file=p.index.file,
                    star=STARS[s],
                    x=p.xy[:, s, 0] + correction[:, 0],
                    y=p.xy[:, s, 1] + correction[:, 1],
                    **r,
                )
            )
        )
    return pd.concat(rows, ignore_index=True)


def run(name, mode):
    df = extract(Patches.load(name), mode)
    write_csv(df, WORK / (name + "-" + mode + ".csv"))
    z = df[df.star == STARS[0]]
    print(name, mode, len(z), z.flux.count())
    for j in range(0, len(z), 100):
        sample = z.iloc[j : j + 100]
        print(
            j,
            *(
                round(v, 2)
                for v in (
                    med(sample.noise),
                    med(sample.flux),
                    100 * mad(sample.flux) / med(sample.flux),
                    100 * mad(sample.aperture) / med(sample.aperture),
                )
            ),
        )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("names", nargs="+")
    parser.add_argument("--mode", choices=["fit", "gauss"], default="fit")
    args = parser.parse_args()
    for visit in args.names:
        run(visit, args.mode)
