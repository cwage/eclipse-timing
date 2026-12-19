"""Fit fixed spectroscopic forecasts with rotating PHOENIX photospheres on the detector grid."""

from dataclasses import dataclass
from functools import lru_cache

import numpy as np
from scipy.ndimage import gaussian_filter1d
from scipy.optimize import least_squares, nnls
from scipy.signal import fftconvolve

from .core import DERIVED, C, table, targets
from .hi_mrs_models import STEP
from .hi_mrs_profile import kernel
from .hi_north_plan import tracks, velocities
from .spectra import CA, WAVE, Spectra

RESOLUTION = {"G": 11500.0, "B": 7500.0, "R": 7500.0}
VSTEP = 5
MAX_WIDTH = 260
TEMP = {360951739: (6000, 6000), 289095474: (6500, 7600)}


@lru_cache(maxsize=1)
def library():
    with np.load(DERIVED / "hi-hot-surfaces.npz") as sed:
        choices = {
            tuple(sed[key][:3]): key.removeprefix("params_")
            for key in sed.files
            if key.startswith("params_")
        }
    return choices


def key(t, metal=0.0, g=4.0):
    return library()[(t, g, metal)]


@lru_cache(maxsize=18)
def templates(arm, model, resolution, epsilon=0.6):
    # All wavelengths in vacuum Angstroms in the high resolution library.
    with np.load(DERIVED / "hi-hot-spectra.npz") as z:
        x = z[f"{arm}_v"]
        raw = z[f"{arm}_{model}"].astype(float)
    # Library resampling included a one-step Gaussian.
    width = np.sqrt((C / (resolution * np.sqrt(8 * np.log(2)))) ** 2 - STEP**2)
    f = gaussian_filter1d(raw, width / STEP)
    # Broad continuum makes the rotation kernel practically irrelevant to the denominator,
    # but apply it consistently to numerator and denominator.
    k = np.exp(-0.5 * (np.arange(-1500, 1501) * STEP / 600) ** 2)
    cont = fftconvolve(f, k / k.sum(), mode="same")
    out = []
    for v in np.arange(0, MAX_WIDTH + VSTEP + 1, VSTEP):
        rot = kernel(v, epsilon)
        out.append(1 - fftconvolve(f, rot, mode="same") / fftconvolve(cont, rot, mode="same"))
    return x, np.array(out)


def broaden(bank, width):
    if not 0 <= width <= MAX_WIDTH:
        raise ValueError("Projected rotation outside template grid")
    q = width / VSTEP
    j = int(q)
    return bank[j] + (q - j) * (bank[j + 1] - bank[j])


def positions(tic):
    sp = Spectra.load(tic)
    d = table("width-quality", DERIVED)
    info = d[d.tic == tic].reset_index(drop=True)
    if not np.array_equal(info.transit_id.astype(int), sp.transit):
        raise ValueError("Invalid Gaia RVS transit order")
    return sp, info


def indices(info, selection):
    if selection == "all":
        return np.arange(len(info))
    if selection == "valid":
        return np.flatnonzero(info.valid)
    if selection == "unflagged":
        return np.flatnonzero(info.valid & ~info.width_outlier)
    if selection == "flagged":
        return np.flatnonzero(info.valid & info.width_outlier)
    raise ValueError(selection)


def shifts(o, t, rec):
    a, b, _ = velocities(t, o, rec)
    return np.stack([a] if rec.model == "one" else [a, b])


def fixed_paths(tic, mask="all"):
    d, origin = tracks(tic)
    return {row.model: row for row in d[d["mask"] == mask].itertuples()}, origin


@dataclass
class Detector:
    arm: str
    x: np.ndarray
    depth: np.ndarray
    basis: np.ndarray
    scale: np.ndarray
    weight: np.ndarray
    motion: bool = False

    def project(self, model):
        val = model * self.weight
        # Nuisance continuum terms in the same metric as the sampled templates.
        coef = np.einsum("ij,ijk->ik", val, self.basis)
        residual = val - np.einsum("ik,ijk->ij", coef, self.basis)
        if self.motion:
            # All masks are identical for this particular check.
            residual -= (self.scale**2) @ residual / np.dot(self.scale, self.scale)
        return residual * self.scale[:, None]

    def components(self, models, speed, gamma, width, resolution=None):
        if len(models) != len(speed) or len(speed) != len(width):
            raise ValueError("Mismatched number of stars")
        shifts = np.broadcast_to(gamma, (len(models),))
        out = []
        for name, v, a, w in zip(models, speed, shifts, width, strict=True):
            x, y = templates(self.arm, name, resolution or RESOLUTION[self.arm])
            out.append(np.interp(self.x - v[:, None] - a, x, broaden(y, w)))
        return np.stack(out)


def detector(arm, x, depth, weight, scale, order=4, motion=False):
    if x.ndim == 1:
        x = np.broadcast_to(x, depth.shape)
    if motion and (np.any(weight != 1) or np.any(x != x[:1])):
        raise ValueError("Shared grid and complete coverage required")
    if (
        x.shape != depth.shape
        or weight.shape != depth.shape
        or len(scale) != len(depth)
        or np.min((weight > 0).sum(axis=1)) < order + 5
    ):
        raise ValueError("Insufficient detector coverage")
    q = (x - x.mean(axis=1)[:, None]) / np.ptp(x, axis=1)[:, None]
    terms = np.polynomial.legendre.legvander(2 * q, order)
    basis = np.linalg.qr(terms * weight[:, :, None])[0]
    return Detector(arm, x, depth, basis, scale, weight, motion)


def rvs(sp, i, region="full", motion=False, order=4, cut=380):
    d = np.min(abs(C * (WAVE[:, None] / CA - 1)), axis=1)
    mask = (WAVE >= 846.5) & (WAVE <= 869.5)
    if region == "metals":
        mask &= d > cut
    elif region == "calcium":
        mask &= d < 300
    elif region != "full":
        raise ValueError(region)
    good = np.isfinite(sp.flux[i]) & np.isfinite(sp.noise[i]) & (sp.noise[i] > 0)
    if motion:
        mask &= good.all(axis=0)
    flux = sp.flux[i][:, mask]
    w = good[:, mask].astype(float)
    x = C * np.log(WAVE[mask] * 10)
    depth = 1 - np.nan_to_num(flux, nan=1.0)
    scale = 1 / np.nanmedian(sp.noise[i], axis=1)
    return detector("G", x, depth, w, scale, order, motion)


def adjust(d, models, speed, gamma, width, resolution=None):
    columns = d.components(models, speed, gamma, width, resolution)
    x = np.column_stack([d.project(col).ravel() for col in columns])
    y = d.project(d.depth).ravel()
    amp, _ = nnls(x, y)
    return (y - x @ amp).reshape(d.depth.shape), amp


def fit(d, models, speed, gamma, starts=None, resolution=None, separate=False):
    n = len(speed)
    if starts is None:
        starts = [[65.0], [135.0]] if n == 1 else [[75.0, 45.0], [55.0, 110.0], [130.0, 25.0]]
    k = n if separate else 1

    def residual(p):
        return adjust(d, models, speed, p[:k], p[k:], resolution)[0].ravel()

    bounds = ([gamma - 65] * k + [2.0] * n, [gamma + 65] * k + [230.0] * n)
    solutions = []
    for w in starts:
        init = np.r_[[gamma] * k, w]
        sol = least_squares(
            residual, init, bounds=bounds, x_scale="jac", diff_step=0.0002, ftol=1e-8, max_nfev=80
        )
        if sol.success:
            solutions.append(sol)
    if not solutions:
        raise ValueError("No projected rotation fit converged")
    best = min(solutions, key=lambda s: s.cost)
    gs = best.x[:k]
    widths = best.x[k:]
    residuals, amp = adjust(d, models, speed, gs, widths, resolution)
    strength = np.sum(amp)
    result = dict(
        gamma=gs[0],
        gamma2=gs[-1] if n > 1 else np.nan,
        width1=widths[0],
        width2=widths[1] if n > 1 else np.nan,
        strength1=amp[0],
        strength2=amp[1] if n > 1 else np.nan,
        fraction=amp[0] / strength if strength else np.nan,
        rss=2 * best.cost,
        pixels=int((d.weight != 0).sum()),
        null=np.sum(d.project(d.depth) ** 2),
        boundary=bool(np.any(best.active_mask) or (amp < 0.001).any()),
        tries=len(solutions),
    )
    return result, residuals


def cases(tic, mask, selection):
    sp, info = positions(tic)
    i = indices(info, selection)
    records, gamma = fixed_paths(tic, mask)
    o = targets().loc[tic]
    paths = {name: shifts(o, sp.t[i], r) for name, r in records.items()}
    return sp, i, paths, gamma
