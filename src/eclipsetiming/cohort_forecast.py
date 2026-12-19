"""Fix both short ephemerides from TARS before measuring follow-up TESS sectors."""

import argparse
from pathlib import Path

import numpy as np
import pandas as pd

from .cohort import identify
from .core import DAY, DERIVED, RESULTS, table, write_csv
from .orbit import orbit, solve


def prediction(o, n):
    t = o.template_btjd + np.asarray(n) * o.rv_days
    return o.change_s + np.asarray(n) * o.slope_s + o.scale * orbit(o, t)[0]


def run(folder, extra=False):
    stars = table("cohort-stars", RESULTS).set_index("tic")
    fits = table("cohort-timing", RESULTS)
    prefix = "cohort-relaxed" if extra else "cohort"
    if extra:
        fits = (
            table("cohort-relaxed-selection", RESULTS)
            .query("tic in [30407196,374017545]")
            .assign(scale=np.nan)
        )
    catalogue = table("cohort-orbits", DERIVED)
    epochs = table(prefix + "-epochs", RESULTS)
    dips = table(prefix + "-dips", RESULTS)
    coords = identify().drop_duplicates("tic").set_index("tic")
    out = []
    for m in fits.itertuples():
        tic = m.tic
        s = stars.loc[tic]
        o = catalogue[
            (catalogue.source_id == s.source_id) & (catalogue.solution_type == "Orbital")
        ].iloc[0]
        d = epochs[epochs.tic == tic]
        origin = np.rint(d.cycle.median())
        n = d.cycle.to_numpy() - origin
        middle = d.rv_offset_s.median()
        y = d.rv_offset_s.to_numpy() - middle
        t0 = s.rv_epoch + origin * s.rv_days + middle / DAY
        z = orbit(o, t0 + n * s.rv_days)[0]
        a = np.column_stack([np.ones(len(n)), n, z])
        linear = solve(a[:, :2], y)
        wide = solve(a, y)
        if not extra and abs(wide[2] - m.scale) > 1.0e-7:
            raise ValueError("Wide orbit mismatch")
        row = dict(
            tic=tic,
            source_id=s.source_id,
            ra=coords.loc[tic].ra,
            dec=coords.loc[tic].dec,
            n_tars=len(d),
            first_tars=int(d.sector.min()),
            last_tars=int(d.sector.max()),
            epoch_btjd=t0 + linear[0] / DAY,
            inner_days=s.rv_days + linear[1] / DAY,
            sigma_phase=dips[(dips.tic == tic) & dips.accepted].sigma.median(),
            template_btjd=t0,
            rv_days=s.rv_days,
            change_s=wide[0] - linear[0],
            slope_s=wide[1] - linear[1],
            scale=wide[2],
        )
        for key in (
            "parallax",
            "period",
            "eccentricity",
            "inclination",
            "t_periastron",
            "arg_periastron",
            "semi_major_axis",
        ):
            row[key] = o[key]
        out.append(row)
    frame = pd.DataFrame(out)
    write_csv(frame, folder / ("extra-forecast.csv" if extra else "cohort-forecast.csv"))
    print(frame[["tic", "last_tars", "epoch_btjd", "inner_days", "scale"]].to_string(index=False))


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out", type=Path, default=RESULTS)
    p.add_argument("--extra", action="store_true")
    args = p.parse_args()
    run(args.out, args.extra)
