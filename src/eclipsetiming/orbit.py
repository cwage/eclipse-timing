"""Line-of-sight coordinate and its derivative, with the Gaia node convention."""

import numpy as np
import pandas as pd
from astropy.time import Time

from .core import AU, BJD0, DAY, RAW, C, table, targets

EPOCH = Time(2017.5, format="jyear", scale="tcb")
# Parameter order for solution_type Orbital, bit_index 8191, Gaia DR4 data model 25.10.12.
ORDER = (
    "ra",
    "dec",
    "parallax",
    "pmra",
    "pmdec",
    "semi_major_axis",
    "arg_periastron",
    "pos_ascending_node",
    "inclination",
    "eccentricity",
    "period",
    "t_periastron",
)
PARAM = (
    "parallax",
    "semi_major_axis",
    "arg_periastron",
    "inclination",
    "eccentricity",
    "period",
    "t_periastron",
)


def orbit_table(folder=RAW) -> pd.DataFrame:
    catalog = table("nss", folder)
    orbital = catalog.loc[catalog.solution_type == "Orbital"].set_index(
        "source_id", verify_integrity=True
    )
    stars = targets()
    for row in stars.itertuples():
        exact = orbital.loc[row.source_id]
        if exact.bit_index != 8191 or not all(
            np.isclose(exact[key], getattr(row, key), atol=1e-10, rtol=1e-12) for key in PARAM
        ):
            raise ValueError(f"Astrometric input changed for {row.source_id}")
    return orbital


def covariance(row) -> np.ndarray:
    """Recover the 7x7 marginal covariance after unpacking all 66 correlations."""
    if int(row.bit_index) != 8191 or row.solution_type != "Orbital":
        raise ValueError("Expected an elliptical astrometric orbit")
    tri = np.fromstring(row.correlations[1:-1], sep=",")
    if len(tri) != 66:
        raise ValueError("Expected 66 off-diagonal correlations")
    corr = np.eye(12)
    corr[np.tril_indices(12, -1)] = tri
    corr = corr + np.tril(corr, -1).T
    np.linalg.cholesky(corr)
    cols = [ORDER.index(k) for k in PARAM]
    sigma = np.array([row[k + "_error"] for k in PARAM])
    return corr[np.ix_(cols, cols)] * np.outer(sigma, sigma)


def gaia_days(btjd):
    """BTJD in TDB to days since J2017.5 in TCB. Transform both epochs before subtracting."""
    return (Time(np.asarray(btjd), BJD0, format="jd", scale="tdb").tcb - EPOCH).to_value("day")


def elements(o) -> np.ndarray:
    return np.array([getattr(o, k) for k in PARAM])


def kepler(m, e):
    """Solve M = E - e sin E in radians for the low-eccentricity targets in this study."""
    if np.any(np.asarray(e) < 0) or np.any(np.asarray(e) >= 1):
        raise ValueError("Non-elliptical trajectory")
    a = np.array(m, dtype=float)
    for _ in range(16):
        step = (a - e * np.sin(a) - m) / (1 - e * np.cos(a))
        a = a - step
        if np.max(abs(step)) < 1.0e-11:
            return a
    raise ValueError("No Kepler convergence")


def projected(days, params):
    """Photocentre displacement (light seconds) and recession speed (km/s).

    Input days have TCB scale. Broadcast rows of seven orbital parameters over
    observing epochs. The relative sign of z and v follows v = c dz/dt.
    """
    px, size, omega, inc, e, period, peri = np.moveaxis(np.asarray(params)[..., None, :], -1, 0)
    w = np.deg2rad(omega)
    am = 2 * np.pi * (days - peri) / period
    ea = kepler(am, e)
    x, y = np.sin(w), np.cos(w) * np.sqrt(1 - e**2)
    amp = size / px * np.sin(np.deg2rad(inc)) * AU / C
    z = amp * (x * (np.cos(ea) - e) + y * np.sin(ea))
    v = amp * (-x * np.sin(ea) + y * np.cos(ea)) * 2 * np.pi * C / (DAY * period * (1 - e * np.cos(ea)))
    return z, v


def orbit(o, btjd):
    return projected(gaia_days(btjd), elements(o))


def design(o, n):
    cycle = np.asarray(n)
    z, _ = orbit(o, o.epoch_btjd + cycle * o.inner_days)
    return np.column_stack((np.ones(len(cycle)), cycle, z))


def solve(x, y):
    coeff, _, rank, _ = np.linalg.lstsq(x, y, rcond=None)
    if rank < x.shape[1]:
        raise ValueError("Insufficient independent design rows")
    return coeff


def rms(x, axis=None):
    return np.sqrt(np.mean(np.square(x), axis=axis))


def summaries(events, tic, secondary=False):
    phase = 0.5 if secondary else 0.0
    mask = (events.tic == tic) & (events.cycle % 1 == phase)
    return (
        events[mask]
        .groupby("sector")
        .agg(
            cycle=("cycle", "median"),
            offset=("offset_s", "median"),
            n=("offset_s", "size"),
            depth=("depth_pct", "median"),
            btjd=("btjd", "median"),
        )
        .sort_values("cycle")
    )
