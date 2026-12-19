"""Test for movement of the image centroid when EPIC 248817572 dims."""

import numpy as np
import pandas as pd
from astropy.coordinates import SkyCoord
from astropy.io import fits
from astropy.wcs import WCS

from .core import DAY, DERIVED, RESULTS, table, targets, write_csv
from .hi_fetch import TIC
from .hi_k2 import CADENCE, read
from .hi_k2_test import MID, roll_basis
from .orbit import solve
from .tess import profile, windows


def centre(d, mask):
    col, row = np.indices(mask.shape)[::-1]
    f = d["pixels"][:, mask].astype(float)
    xy = np.stack((col[mask], row[mask]), axis=1)
    return (f @ xy) / f.sum(1, keepdims=True)


def motion_design(motion, degree):
    u, v = roll_basis(motion)
    vals = [u**j for j in range(1, degree + 1)]
    if degree > 1:
        vals.extend([v, v * u, v * u**2, v**2])
    return np.column_stack(vals)


def projected(o, data, mask, when, phase, degree):
    """Estimate the shift of the centroid per fractional drop in total flux.

    For a lost-light fraction h, the in-eclipse centroid is the baseline plus
    (baseline - source position) * h/(1-h). Fit the relative shift, removing
    a separate smooth background from each window and a common roll trend.
    """
    t = data["t"]
    centre_xy = centre(data, mask) - data["motion"]
    base = np.median(centre_xy, axis=0)
    roll = motion_design(data["motion"], degree)
    arr = []
    for k, i, a in windows(o, t):
        if k % 1 != phase:
            continue
        if (when == "first" and np.median(t[i]) >= MID) or (when == "last" and np.median(t[i]) < MID):
            continue
        # Use the same fixed centre and scale throughout. The shallower dips
        # serve only as a check because their per-event centroids are noisy.
        drop = (0.03 if phase == 0 else 0.0037) * profile(
            a - 500 / (DAY * o.inner_days), o.sigma_phase, CADENCE / o.inner_days
        )
        x = np.polynomial.polynomial.polyvander(a / 0.1, 2)
        raw = np.column_stack([drop / (1 - drop), roll[i], centre_xy[i] - base])
        arr.append(raw - x @ solve(x, raw))
    return base, arr


def slope(arr):
    r = np.vstack(arr)
    b = solve(r[:, :-2], r[:, -2:])
    return b[0], np.sqrt(np.mean((r[:, -2:] - r[:, :-2] @ b) ** 2))


def run():
    data = read()
    o = targets().loc[TIC]
    star = SkyCoord(o.ra, o.dec, unit="deg")
    wcs = WCS(fits.Header.fromstring(str(data["wcs"])))
    expected = np.array(wcs.world_to_pixel(star), dtype=float)
    rows = []
    for name in ("mask", "allpix"):
        mask = data[name]
        for when in ("all", "first", "last"):
            for phase in [0.0, 0.5]:
                for degree in (2, 4, 6):
                    ref, arr = projected(o, data, mask, when, phase, degree)
                    diff, scatter = slope(arr)
                    deletion = np.array([slope(arr[:j] + arr[j + 1 :])[0] for j in range(len(arr))])
                    loss = ref - diff
                    a = wcs.pixel_to_world(*ref)
                    b = wcs.pixel_to_world(*loss)
                    rows.append(
                        dict(
                            method=name,
                            subset=when,
                            phase=phase,
                            degree=degree,
                            n=len(arr),
                            ref_x=ref[0],
                            ref_y=ref[1],
                            star_x=expected[0],
                            star_y=expected[1],
                            loss_x=loss[0],
                            loss_y=loss[1],
                            displacement_pix=np.linalg.norm(diff),
                            residual_pix=scatter,
                            change_omit_one_pix=np.linalg.norm(deletion - diff, axis=1).max(),
                            sep_bright_as=a.separation(b).arcsec,
                            sep_gaia_as=b.separation(star).arcsec,
                        )
                    )
    loc = pd.DataFrame(rows)
    write_csv(loc, RESULTS / "hi-k2-position.csv")
    field = table("field", folder=DERIVED)
    print(field[field.tic == TIC].to_string(index=False))
    print(loc[(loc.phase == 0.0) & (loc.degree == 4)].round(4).to_string(index=False))


if __name__ == "__main__":
    run()
