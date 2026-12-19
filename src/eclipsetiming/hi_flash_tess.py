"""Measure the short TESS brightenings, simultaneous control stars and difference images."""

import argparse
from pathlib import Path

import numpy as np
import pandas as pd
from astropy.coordinates import SkyCoord

from .core import DAY, DERIVED, RESULTS, table, targets, write_csv
from .hi_fetch import TIC
from .hi_flash_position import centroid
from .hi_flash_tess_data import PEAKS
from .hi_tess import read


def window(dt, order=1):
    """Return indices in cadences and weights for interpolation using only the flanks."""
    n = round(600 / dt)
    if not np.isclose(n * dt, 600, atol=0.5):
        raise ValueError("Unexpected TESS cadence")
    steps = np.arange(-6 * n, 11 * n + 1)
    side = (steps <= -2 * n) | (steps >= 7 * n)
    core = (steps >= -n) & (steps <= 2 * n)
    matrix = np.polynomial.polynomial.polyvander(steps / (10 * n), order)
    predict = np.zeros((len(steps), len(steps)))
    predict[:, side] = matrix @ np.linalg.pinv(matrix[side])
    return steps, core, predict


def other_orbit(t, y, at, loop):
    """No interpolation through large gaps."""
    want = at + loop
    i = np.clip(np.searchsorted(t, want), 1, len(t) - 1)
    a = np.interp(want, t, y, left=np.nan, right=np.nan)
    a[t[i] - t[i - 1] > 1.5 * np.median(np.diff(t))] = np.nan
    return a


def local(y, left, core, predict):
    expected = predict @ y
    excess = 100 * (y / expected - 1)
    return dict(
        level=expected[left],
        peak_pct=excess[left],
        mean_pct=excess[core].mean(),
        peak_delta=y[left] - expected[left],
        mean_delta=(y - expected)[core].mean(),
    )


def shared(stars, k, t, j, steps, core, predict):
    sample = stars[stars.sector == k]
    for id_, df in sample.groupby("source_id"):
        sel = df.set_index("idx").loc[j + steps]
        if not np.allclose(sel.btjd, t[j + steps], rtol=0, atol=1e-7) or sel.quality.any():
            raise ValueError("Control time or flag mismatch")
        if sel.frame.duplicated().any() or not np.isfinite(sel.flux).all():
            raise ValueError("Repeated or missing comparison")
        r = sel.loc[j]
        yield dict(
            sector=k,
            idx=j,
            source_id=id_,
            frame=r.frame,
            arcmin=r.arcmin,
            mag=r.mag,
            **local(sel.flux.to_numpy(), np.flatnonzero(steps == 0).item(), core, predict),
        )


def differentials(o, t, j, peaks, steps, dt):
    """Actual control windows, disjoint within the control set, away from expected eclipses."""
    phase = (t - o.epoch_btjd) / o.inner_days
    clean = abs(phase - 0.5 * np.rint(2 * phase)) > 0.055
    for peak in peaks:
        clean &= abs(t - t[peak]) > 0.2
    # Keep the sampling and all gaps as observed. Skip to the first eligible new window.
    windows = []
    stop = -1
    for i in range(-steps[0], len(t) - steps[-1]):
        if i + steps[0] <= stop:
            continue
        idx = i + steps
        if clean[idx].all() and np.all(np.diff(t[idx]) * DAY < 1.3 * dt):
            windows.append(idx)
            stop = idx[-1]
    if not windows or any(j in z for z in windows):
        raise ValueError("Missing or contaminated validation set")
    return np.array(windows)


def source(x, y, template, mask, wcs, star):
    dw = centroid(x, mask)
    center = centroid(y, mask)
    e = centroid(template, mask)
    dot = x[mask] @ template[mask]
    corr = dot / (np.linalg.norm(x[mask]) * np.linalg.norm(template[mask]))
    return dict(
        x=dw[0],
        y=dw[1],
        from_eclipse_pix=np.linalg.norm(dw - e),
        from_light_pix=np.linalg.norm(dw - center),
        from_gaia_as=star.separation(wcs.pixel_to_world(*dw)).arcsec,
        cosine=corr,
        largest_share=np.max(x[mask]) / x[mask].sum(),
        peak_inside=bool(mask.ravel()[np.argmax(x)]),
        n_above_1pct=sum(x[mask] > 0.01 * x[mask].sum()),
    )


def recover(measured, empty, mold, mask, exposure):
    """Scale a matched template and add it to actual off-event differences."""
    ref = mold[mask]
    size = measured[mask].sum()
    injected = empty + mold[None] * size / ref.sum()
    center = centroid(mold, mask)
    error = np.array([np.linalg.norm(centroid(v, mask) - center) for v in injected])
    offset = np.linalg.norm(centroid(measured, mask) - center)
    residual = empty[:, mask].sum(axis=1)
    return dict(
        mold=exposure,
        windows=len(empty),
        offset=offset,
        median_error=np.median(error),
        p95_error=np.quantile(error, 0.95),
        farther=np.count_nonzero(error >= offset),
        higher=np.count_nonzero(residual >= size),
        mean_signal=size,
        max_unaltered=residual.max(),
        scatter_unaltered=1.4826 * np.median(abs(residual - np.median(residual))),
    )


def measure(folder):
    o = targets().loc[TIC]
    star = SkyCoord(o.ra, o.dec, unit="deg")
    stars = table("hi-tess-controls", DERIVED)
    drops = table("hi-tess-maps", RESULTS)
    locs = []
    frames = []
    maps = []
    tests = []
    field = []
    for k, t, pixels, mask, wcs in read():
        with np.load(DERIVED / "curves.npz") as a:
            flux, sky = a[f"t{TIC}_s{k}"][:, 1:3].T
        eclipse = (
            drops[(drops.sector == k) & (drops.phase == 0)]
            .sort_values(["y", "x"])
            .missing.to_numpy()
            .reshape(13, 13)
        )
        dt = round(np.median(np.diff(t)) * DAY)
        steps, core, predict = window(dt)
        left = int(np.flatnonzero(steps == 0).item())
        for j in PEAKS[k]:
            use = j + steps
            if not np.all(np.diff(t[use]) * DAY < 1.3 * dt):
                raise ValueError("Photometry gap at peak")
            s = (
                stars[(stars.sector == k) & stars.idx.isin(use)]
                .drop_duplicates("idx")
                .set_index("idx")
                .loc[use]
            )
            if len(s) != len(use) or s.frame.duplicated().any():
                raise ValueError("Cadence mismatch")
            obs = flux[use]
            at = t[use]
            before = other_orbit(t, flux, at, -o.inner_days)
            after = other_orbit(t, flux, at, o.inner_days)
            f0 = (before + after) / 2
            field.extend(shared(stars, k, t, j, steps, core, predict))
            nearby = differentials(o, t, j, PEAKS[k], steps, dt)
            data = pixels[use].astype(float)
            for degree in (1, 2):
                op = window(dt, degree)[2]
                base = (op @ data.reshape(len(steps), -1)).reshape(data.shape)
                excess = data - base
                expected = op @ obs
                if not np.allclose(base[:, mask].sum(1), expected, rtol=1e-6):
                    raise ValueError("Saved photometry does not match the images")
                for mode, group in [("average", core), ("one", steps == 0)]:
                    delta = excess[group].mean(axis=0)
                    image = base[group].mean(axis=0)
                    coeff = (np.eye(len(steps)) - op)[group].mean(axis=0)
                    noise = np.einsum("j,ijmn->imn", coeff, pixels[nearby], optimize=True)
                    tag = dict(sector=k, idx=j, order=degree, sample=mode)
                    for label, model in (("eclipse", eclipse), ("star", image)):
                        tests.append(dict(**tag, **recover(delta, noise, model, mask, label)))
                    locs.append(
                        dict(
                            **tag,
                            utc=s.utc.loc[j],
                            frame=s.frame.loc[j],
                            btjd=t[j],
                            phase=((t[j] - o.epoch_btjd) / o.inner_days) % 1,
                            cadence_s=dt,
                            n=len(at[group]),
                            **local(obs, left, core, op),
                            sky_delta=local(sky[use], left, core, op)["peak_delta"] * mask.sum(),
                            previous_pct=100 * (obs[left] / before[left] - 1),
                            following_pct=100 * (obs[left] / after[left] - 1),
                            adjacent_pct=100 * (obs[left] / f0[left] - 1),
                            core_equiv_s=np.sum((obs / expected - 1)[core]) * dt,
                            core_adjacent_s=np.sum((obs / f0 - 1)[core]) * dt,
                            first_hour_adjacent_s=np.sum(
                                (obs / f0 - 1)[(steps >= 0) & (steps * dt < 3600)]
                            )
                            * dt,
                            first_hour_local_s=np.sum(
                                (obs / expected - 1)[(steps >= 0) & (steps * dt < 3600)]
                            )
                            * dt,
                            **source(delta, image, eclipse, mask, wcs, star),
                        )
                    )
                    if degree == 1:
                        for y, x in np.ndindex(image.shape):
                            maps.append(
                                dict(
                                    **tag,
                                    y=y,
                                    x=x,
                                    inside=mask[y, x],
                                    measured=image[y, x] + delta[y, x],
                                    expected=image[y, x],
                                    excess=delta[y, x],
                                    eclipse=eclipse[y, x],
                                )
                            )
                frames.append(
                    pd.DataFrame(
                        dict(
                            sector=k,
                            idx=j,
                            degree=degree,
                            relative=steps,
                            btjd=at,
                            minute=(at - t[j]) * 1440,
                            utc=s.utc.to_numpy(),
                            frame=s.frame.to_numpy(),
                            sky=sky[use],
                            total=obs,
                            previous=before,
                            following=after,
                            baseline=expected,
                            excess_pct=100 * (obs / expected - 1),
                            adjacent_pct=100 * (obs / f0 - 1),
                        )
                    )
                )
    summary = pd.DataFrame(locs)
    controls = pd.DataFrame(field)
    print(
        summary[summary["sample"] == "average"][
            [
                "sector",
                "idx",
                "order",
                "peak_pct",
                "mean_pct",
                "adjacent_pct",
                "core_equiv_s",
                "from_eclipse_pix",
                "cosine",
                "sky_delta",
            ]
        ]
        .round(3)
        .to_string(index=False)
    )
    print(controls.groupby(["sector", "idx"])[["peak_pct", "mean_pct"]].agg(["min", "max"]).round(3))
    for name, df in [
        ("events", summary),
        ("controls", controls),
        ("recover", pd.DataFrame(tests)),
        ("pixels", pd.DataFrame(maps)),
        ("flux", pd.concat(frames, ignore_index=True)),
    ]:
        write_csv(df, folder / f"hi-flash-tess-{name}.csv")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out", type=Path, default=RESULTS)
    measure(p.parse_args().out)
