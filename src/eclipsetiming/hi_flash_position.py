"""Recover the position of the July brightening with pointing-matched K2 pixel templates."""

import argparse
from pathlib import Path

import numpy as np
import pandas as pd
from astropy.coordinates import SkyCoord
from astropy.io import fits
from astropy.wcs import WCS

from .core import RESULTS, table, targets, write_csv
from .hi_fetch import TIC
from .hi_flash import detector
from .hi_flash_data import PEAK
from .hi_k2 import read

ROW, COL = np.indices((13, 13))


def centroid(p, m):
    z = p[m]
    return np.array([z @ COL[m], z @ ROW[m]]) / z.sum()


def quiescent(data):
    o = targets().loc[TIC]
    q = (data["t"] - o.epoch_btjd) / o.inner_days
    return (abs(q - 0.5 * np.rint(q * 2)) > 0.07) & (abs(data["cadenceno"] - PEAK) > 70)


def match(data, quiet, j, n, order):
    """Predict the unit flux image by a local polynomial in position at fixed cadence."""
    delta = data["motion"] - data["motion"][j]
    distance = np.linalg.norm(delta, axis=1)
    eligible = quiet & (abs(data["t"] - data["t"][j]) > 1.0)
    keep = np.flatnonzero(eligible)
    idx = keep[np.argsort(distance[eligible])[:n]]
    if len(idx) != n:
        raise ValueError("Insufficient pointing matches")
    x, y = delta[idx].T
    model = [np.ones(n)]
    if order > 0:
        model.extend([x, y])
    if order > 1:
        model.extend([x * x, x * y, y * y])
    h = np.column_stack(model)
    weights = np.linalg.pinv(h)[0]
    templates = data["pixels"][idx].astype(float) / data["flux"][idx, None, None]
    expected = np.tensordot(weights, templates, axes=(0, 0))
    if abs(expected[data["mask"]].sum() - 1) > 1e-6:
        raise ValueError("Invalid expected total")
    return expected, distance[idx[-1]], np.linalg.norm(weights)


def comparison(data, quiet, j, n, degree, relative=0):
    normal, radius, noise = match(data, quiet, j, n, degree)
    source = data["pixels"][j].astype(float) * (1 + relative)
    return normal, source, radius, noise


def nearby_map(data, quiet, j, base, n, order):
    normal, obs, rad, noise = comparison(data, quiet, j, n, order)
    image = normal * base
    return image, obs - image, rad, noise


def events(data, quiet, history):
    frames = []
    rows = []
    o = targets().loc[TIC]
    w = WCS(fits.Header.fromstring(str(data["wcs"])))
    star = SkyCoord(o.ra, o.dec, unit="deg")
    nominal = (
        table("hi-k2-position", RESULTS)
        .query("method=='mask' and subset=='all' and phase==0 and degree==4")
        .iloc[0]
    )
    eclipse = np.array([nominal.loss_x, nominal.loss_y])
    extra = detector(data)
    central = history[(history.series == "sap") & history.relative.between(0, 3)]
    for r in central.itertuples():
        j = np.flatnonzero(data["cadenceno"] == r.cadence).item()
        for n, order in ((10, 0), (30, 1), (60, 1), (120, 2)):
            baseline, excess, rad, noise = nearby_map(data, quiet, j, r.baseline, n, order)
            if n == 60 and r.method == "adjacent":
                m = data["allpix"]
                frames.append(
                    pd.DataFrame(
                        dict(
                            cadence=r.cadence,
                            row=ROW[m],
                            col=COL[m],
                            aperture=data["mask"][m],
                            observed=data["pixels"][j][m].astype(float),
                            predicted=baseline[m],
                            extra=excess[m],
                            counts=extra["counts"][j][m].astype(int),
                            cosmic=extra["cosmic"][j][m].astype(float),
                        )
                    )
                )
            for name in ("mask", "allpix"):
                mask = data[name]
                if excess[mask].sum() <= 0:
                    raise ValueError("Brightening flux missing")
                ref = centroid(baseline, mask)
                delta = centroid(excess, mask)
                pos = delta - data["motion"][j]
                a = w.pixel_to_world(*pos)
                b = w.pixel_to_world(*(ref - data["motion"][j]))
                lost = w.pixel_to_world(*eclipse)
                diff = excess[mask]
                unit = baseline[mask] / baseline[mask].sum()
                rows.append(
                    dict(
                        cadence=r.cadence,
                        baseline=r.method,
                        n=n,
                        order=order,
                        mask=name,
                        near_radius=rad,
                        weight_norm=noise,
                        motion_x=data["motion"][j, 0],
                        motion_y=data["motion"][j, 1],
                        x=pos[0],
                        y=pos[1],
                        dx=delta[0] - ref[0],
                        dy=delta[1] - ref[1],
                        distance_pix=np.linalg.norm(delta - ref),
                        sep_gaia_as=a.separation(star).arcsec,
                        sep_bright_as=a.separation(b).arcsec,
                        sep_eclipse_as=a.separation(lost).arcsec,
                        total=diff.sum(),
                        max_fraction=diff.max() / diff.sum(),
                        n_positive=sum(diff > 0.01 * diff.sum()),
                        similarity=(diff @ unit) / (np.linalg.norm(diff) * np.linalg.norm(unit)),
                    )
                )
    return pd.DataFrame(rows), pd.concat(frames, ignore_index=True)


def controls(data, quiet, history):
    """Check the centroid bias on synthetic events at the observed fractional amplitudes."""
    select = history[
        (history.series == "sap") & (history.method == "adjacent") & history.relative.between(0, 3)
    ]
    rows = []
    m = data["mask"]
    for j in np.flatnonzero(quiet)[::4]:
        template, obs, rad, noise = comparison(data, quiet, j, 60, 1)
        ref = centroid(obs, m)
        for r in select.itertuples():
            y = obs * (1 + r.excess_pct / 100) - template * data["flux"][j]
            pos = centroid(y, m)
            rows.append(
                dict(
                    cadence=data["cadenceno"][j],
                    test=r.cadence,
                    distance_pix=np.linalg.norm(pos - ref),
                    dx=pos[0] - ref[0],
                    dy=pos[1] - ref[1],
                    near_radius=rad,
                    weight_norm=noise,
                )
            )
    return pd.DataFrame(rows)


def run(folder):
    data = read()
    quiet = quiescent(data)
    history = table("hi-flash-history", RESULTS)
    cases, frames = events(data, quiet, history)
    test = controls(data, quiet, history)
    print(cases.query("mask=='mask' and baseline=='adjacent' and n==60").round(4).to_string(index=False))
    print(test.groupby("test").distance_pix.quantile([0.5, 0.9, 0.95]).unstack().round(3).to_string())
    for key, df in [("positions", cases), ("images", frames), ("recover", test)]:
        write_csv(df, folder / ("hi-flash-" + key + ".csv"))


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out", type=Path, default=RESULTS)
    run(p.parse_args().out)
