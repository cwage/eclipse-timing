"""Conditional sizes if the fast profile traces one star and the slow profile the outer object."""

import argparse
from pathlib import Path

import numpy as np
import pandas as pd

from .core import AU, DAY, PRIMARY, RESULTS, table, targets, write_csv
from .physical import mass_function
from .profile_timing import locked


def geometry(o, p):
    """Calculate one hypothesis. Retain unphysical fits and both possible node choices."""
    a, b = p.A, p.B
    delta = a - b
    if not np.isfinite([a, b, p.K, p.period]).all() or p.K <= 0 or p.period <= 0:
        raise ValueError("Invalid velocity scale")
    if a * b >= 0:
        return {"opposed": False, "possible": False}
    # Orbital lengths are deprojected. A and B use the same signed reference velocity.
    outer_au = abs(delta) * o.semi_major_axis / o.parallax
    total = mass_function(outer_au, o.period)
    fraction = a / delta
    outer = total * fraction
    pair = total * (1 - fraction)
    # Inner orbit circular, edge on. The fast profile follows star 1.
    a1 = p.K * DAY * p.period / (2 * np.pi * AU)
    inner_au = (pair / mass_function(1.0, p.period)) ** (1.0 / 3.0)
    secondary = pair * (a1 / inner_au)
    primary = pair - secondary
    row = dict(
        opposed=True,
        outer_au=outer_au,
        total_mass=total,
        outer_mass=outer,
        pair_mass=pair,
        mass_fraction=fraction,
        inner_au=inner_au,
        fast_au=a1,
        fast_mass=primary,
        secondary_mass=secondary,
        secondary_fraction=a1 / inner_au,
        K2_kms=p.K * primary / secondary if primary > 0 else np.nan,
    )
    allowed = False
    for name, direction in [("plus", 1), ("minus", -1)]:
        # The 180 degree ambiguity of the astrometric node changes both signs together.
        beta = (a - direction) / delta
        ok = 0 <= beta <= 1
        allowed = allowed or ok
        row["light_" + name] = beta
        row["allowed_" + name] = ok
        # Reference signal in microarcseconds assuming negligible light from star 2.
        row["dark_" + name + "_uas"] = (
            1000 * o.parallax * (1 - beta) * a1 if ok and primary > 0 else np.nan
        )
    return dict(**row, possible=allowed and primary > 0)


def models():
    full, _ = locked(RESULTS)
    fits = pd.concat([full, table("trimmed-profiles", RESULTS), table("broad-fits", RESULTS)])
    objects = targets()
    rows = []
    for p in fits[fits.model == "outer"].itertuples():
        if p.tic in PRIMARY:
            rows.append(
                dict(
                    tic=p.tic,
                    selection=p.mask,
                    omitted=p.excluded,
                    n=p.n,
                    boundary=p.at_boundary,
                    A=p.A,
                    B=p.B,
                    K=p.K,
                    period=p.period,
                    **geometry(objects.loc[p.tic], p),
                )
            )
    return pd.DataFrame(rows)


def run(folder):
    data = models()
    write_csv(data, folder / "inner-scale.csv")
    print(data[data.omitted == -1].round(4).to_string(index=False))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=RESULTS)
    run(parser.parse_args().out)
