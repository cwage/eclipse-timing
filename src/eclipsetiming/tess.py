"""Extract sky-subtracted counts, re-time the events and locate the variable light."""

import argparse
import json
import warnings
from dataclasses import dataclass
from pathlib import Path

import numpy as np
import pandas as pd
from astropy.coordinates import SkyCoord
from astropy.io import fits
from astropy.wcs import WCS, FITSFixedWarning
from scipy.interpolate import CubicSpline
from scipy.optimize import minimize_scalar
from scipy.special import ndtr

from .core import BJD0, DAY, DERIVED, RAW, C, cutout, ephemeris, table, targets, write_csv
from .orbit import solve


@dataclass
class Sector:
    t: np.ndarray
    flux: np.ndarray
    use: np.ndarray
    sky: np.ndarray
    correction: np.ndarray
    pixels: np.ndarray
    dt: float
    x: float
    y: float
    wcs: WCS
    aperture: np.ndarray
    distance: np.ndarray


def barycentric(sector, data, star):
    raw = ephemeris(sector).read_text()
    lines = raw.split("$$SOE")[1].split("$$EOE")[0].strip().splitlines()
    xyz = np.array([[float(row.split(",")[j]) for j in (0, 2, 3, 4)] for row in lines])
    if not np.allclose(np.diff(xyz[:, 0]), 0.125):
        raise ValueError("Unexpected spacecraft ephemeris cadence")
    position = CubicSpline(xyz[:, 0], xyz[:, 1:], extrapolate=False)
    spacecraft = BJD0 + data["TIME"].astype(float) - data["TIMECORR"].astype(float)
    corrected = spacecraft.copy()
    finite = np.isfinite(spacecraft)
    corrected[finite] += position(spacecraft[finite]) @ star.cartesian.xyz.value / (C * DAY)
    if not np.isfinite(corrected[finite]).all():
        raise ValueError("Spacecraft ephemeris does not cover these exposures")
    return corrected - BJD0


def extract(tic: int, sector: int, o) -> tuple[dict, Sector | None]:
    star = SkyCoord(o.ra, o.dec, unit="deg")
    with fits.open(cutout(tic, sector)) as hd:
        header, d = hd[1].header, hd[1].data
        if (
            hd[0].header["SECTOR"] != sector
            or header["TIMESYS"] != "TDB"
            or header["TIMEPIXR"] != 0.5
            or header["BJDREFI"] != BJD0
        ):
            raise ValueError("Wrong sector or unexpected timestamp convention")
        dt = header["TIMEDEL"]
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", FITSFixedWarning)
            wcs = WCS(hd[2].header)
        x, y = map(float, wcs.world_to_pixel(star))
        row, col = np.indices(hd[2].data.shape)
        x0, y0 = header["1CRV4P"] - header["1CRP4P"], header["2CRV4P"] - header["2CRP4P"]
        sky_area = (col + x0 >= 44) & (col + x0 < 2092) & (row + y0 >= 0) & (row + y0 < 2048)
        distance = np.hypot(col - x, row - y)
        info = dict(
            tic=tic,
            sector=sector,
            camera=hd[0].header["CAMERA"],
            ccd=hd[0].header["CCD"],
            x=x + x0,
            y=y + y0,
            cadence_s=dt * DAY,
            total=len(d),
            quality_zero=int(sum(d["QUALITY"] == 0)),
        )
        if not sky_area[round(y), round(x)]:
            return dict(**info, kept=0, status="off active detector"), None
        t = barycentric(sector, d, star)
        valid = (d["QUALITY"] == 0) & np.isfinite(t)
        t = t[valid]
        if (np.diff(t) <= 0).any():
            raise ValueError("Nonmonotonic time")
        correction = (t - d["TIME"][valid]) * DAY
        pix = d["FLUX"][valid].astype(float)
    sky = np.nanmedian(pix[:, sky_area & (distance > 4.7)], axis=1)
    pix -= sky[:, None, None]
    masks = np.stack([sky_area & (distance < r) for r in (2.50, 1.65, 3.30)])
    counts = np.column_stack([pix[:, mask].sum(axis=1) for mask in masks])
    good = np.isfinite(counts) & (sky[:, None] < np.nanmedian(sky) + 80)
    for j, values in enumerate(counts.T):
        good[:, j] &= np.abs(values / np.median(values[good[:, j]]) - 1) < 0.25
    info.update(
        status="used",
        kept=int(good[:, 0].sum()),
        t0=t[0],
        t1=t[-1],
        sky_limit=np.nanmedian(sky) + 80,
        correction_s=np.median(correction[good[:, 0]]),
    )
    return info, Sector(t, counts, good, sky, correction, pix, dt, x, y, wcs, masks[0], distance)


def profile(phase, width, duration):
    """Unit-height Gaussian averaged over the nominal exposure cadence."""
    return (
        (ndtr((phase + duration / 2) / width) - ndtr((phase - duration / 2) / width))
        * np.sqrt(2 * np.pi)
        * width
        / duration
    )


def fit_window(a, y, sigma, dt, degree=2):
    base = np.polynomial.polynomial.polyvander(a / 0.1, degree)

    def model(center):
        return np.column_stack((base, -profile(a - center, sigma, dt)))

    def cost(center):
        x = model(center)
        return np.sum((y - x @ solve(x, y)) ** 2)

    optimum = minimize_scalar(cost, method="bounded", bounds=(-0.02, 0.02), options={"xatol": 1.0e-9})
    if not optimum.success:
        raise ValueError("Unconverged timing")
    x = model(optimum.x)
    beta = solve(x, y)
    scatter = np.sqrt(optimum.fun / len(y))
    # The last row maps each pixel's time series to lost light at the fitted phase.
    weights = np.linalg.pinv(x)[-1]
    return optimum.x, beta[-1], scatter, weights


def windows(o, t, half=0.1):
    phase = (t - o.epoch_btjd) / o.inner_days
    for k in np.unique(np.rint(phase * 2) * 0.5):
        i = np.arange(*np.searchsorted(phase, [k - half, k + half]))
        if len(i) < 7:
            continue
        a = phase[i] - k
        if abs(a).min() > 0.021 or a.min() > -0.045 or a.max() < 0.045:
            continue
        yield k, i, a


def measure(o, t, counts, exposure, *, half=0.1, width=1.0, degree=2, primary_only=False):
    y = counts / np.median(counts) - 1
    for cycle, i, a in windows(o, t, half):
        if primary_only and cycle % 1:
            continue
        d, depth, scatter, weights = fit_window(
            a, y[i], o.sigma_phase * width, exposure / o.inner_days, degree
        )
        yield (
            dict(
                cycle=cycle,
                btjd=o.epoch_btjd + (cycle + d) * o.inner_days,
                offset_s=d * o.inner_days * DAY,
                depth_pct=depth * 100,
                rms_pct=scatter * 100,
                exposures=len(i),
                boundary=abs(d) > 0.01999,
            ),
            i,
            weights,
        )


def centroid(im):
    """3x3 positive centre of light about the strongest pixel in the entire field."""
    row, col = np.indices(im.shape)
    j, i = np.unravel_index(np.nanargmax(im), im.shape)
    ix = (abs(col - i) <= 1) & (abs(row - j) <= 1)
    w = np.maximum(0, im[ix])
    return np.array([np.average(z[ix], weights=w) for z in (col, row)])


def localize(data: Sector, lost: list, ref: np.ndarray):
    image = np.nanmedian(lost, axis=0)
    loc, field = centroid(image), centroid(ref)
    a, b = data.wcs.pixel_to_world(*loc), data.wcs.pixel_to_world(data.x, data.y)
    return dict(
        n=len(lost),
        dx_pix=loc[0] - data.x,
        dy_pix=loc[1] - data.y,
        offset_arcsec=a.separation(b).arcsec,
        field_diff_pix=np.linalg.norm(loc - field),
        lost_e_s=image[data.aperture].sum(),
        peak_in_aperture=bool(data.aperture.flat[np.nanargmax(image)]),
    )


def build(folder: Path):
    intake, positions, events, settings, background = [], [], [], [], []
    curves: dict = {}
    for tic, o in targets().iterrows():
        field = table(f"neighbours-{tic}", RAW)
        coords = SkyCoord(field.ra, field.dec, unit="deg")
        sep = coords.separation(SkyCoord(o.ra, o.dec, unit="deg")).arcsec
        central = field.source_id == o.source_id
        if central.sum() != 1 or sep[central][0] > 0.01:
            raise ValueError("Inconsistent target coordinates")
        delta = field.phot_g_mean_mag - field.phot_g_mean_mag[central].item()
        for radius in (10, 30, 55, 90):
            near = (sep < radius) & ~central
            good = near & delta.notna()
            background.append(
                dict(
                    tic=tic,
                    radius_arcsec=radius,
                    others=near.sum(),
                    no_g=(near & ~good).sum(),
                    brightest_delta_g=delta[good].min(),
                    max_single_g_pct=(100 / (1 + 10 ** (0.4 * delta[good].min())))
                    if good.any()
                    else 0.0,
                )
            )
        visits = json.loads((RAW / f"sectors-{tic}.json").read_text())["results"]
        for sector in sorted({int(c["sector"]) for c in visits}):
            meta, data = extract(tic, sector, o)
            intake.append(meta)
            if data is None:
                print(tic, sector, meta["status"])
                continue
            accepted = data.use[:, 0]
            t, f, pix = data.t[accepted], data.flux[accepted, 0], data.pixels[accepted]
            curves[f"t{tic}_s{sector}"] = np.column_stack(
                (t, f, data.sky[accepted], data.correction[accepted])
            )
            lost: dict[float, list] = {0: [], 0.5: []}
            obs = []
            # Match the archived analysis using the observed median cadence in BJD.
            meta["width_s"] = np.median(np.diff(t)) * DAY
            for row, i, weights in measure(o, t, f, meta["width_s"] / DAY):
                rec = dict(tic=tic, sector=sector, **row)
                events.append(rec)
                obs.append(rec)
                lost[row["cycle"] % 1].append(np.tensordot(weights, pix[i], axes=(0, 0)))
            ref = np.nanmedian(pix, axis=0)
            for phase, images in lost.items():
                positions.append(
                    dict(tic=tic, sector=sector, phase=phase, **localize(data, images, ref))
                )
            ranges = dict(tic=tic, sector=sector)
            for j, name, opts in [
                (1, "tight", dict(half=0.09)),
                (2, "wide", dict(half=0.12, width=1.10)),
                (0, "cubic", dict(half=0.115, degree=3)),
            ]:
                mask = data.use[:, j]
                out = measure(
                    o,
                    data.t[mask],
                    data.flux[mask, j],
                    np.median(np.diff(data.t[mask])),
                    primary_only=True,
                    **opts,
                )
                ranges[name + "_s"] = np.median([record["offset_s"] for record, _, _ in out])
            settings.append(ranges)
            print(tic, sector, len(t), len(obs))
    output = folder / "curves.npz"
    folder.mkdir(parents=True, exist_ok=True)
    if not output.exists():
        with output.open("xb") as f:
            np.savez_compressed(f, **curves)
    else:
        with np.load(output, allow_pickle=False) as z:
            if set(z.files) != set(curves) or any(
                not np.array_equal(z[k], v) for k, v in curves.items()
            ):
                raise ValueError("Cached exposure data differ")
    for name, rows in [
        ("visits", intake),
        ("localization", positions),
        ("events", events),
        ("sensitivity", settings),
        ("field", background),
    ]:
        write_csv(pd.DataFrame(rows), folder / f"{name}.csv")


def compare(folder):
    keys = ["tic", "sector", "cycle"]
    old, new = table("timings"), table("events", folder)
    c = old.merge(new, on=keys, suffixes=("_old", "_new"), how="outer", indicator=True, validate="1:1")
    print("matching windows", c._merge.value_counts().to_dict())
    print(c.loc[c._merge != "both", keys + ["_merge"]].head(10).to_string(index=False))
    for key in ("offset_s", "depth_pct", "rms_pct", "exposures"):
        diff = abs(c[key + "_new"] - c[key + "_old"])
        print(key, np.round(diff.quantile([0.5, 0.95, 1]).to_numpy(), 7))
    s = table("sensitivity", folder).merge(table("apertures"), on=keys[:2], suffixes=("", "_old"))
    for key in ("tight_s", "wide_s", "cubic_s"):
        print(key, abs(s[key] - s[key + "_old"]).max())


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out", type=Path, default=DERIVED)
    args = p.parse_args()
    build(args.out)
    compare(args.out)
