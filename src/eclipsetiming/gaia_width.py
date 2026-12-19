"""Compare an independently reduced line broadening indicator with the eclipse-clock prediction."""

import argparse
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import spearmanr

from .core import DERIVED, PRIMARY, RESULTS, table, targets, write_csv
from .line_power import compare, indicators, physics
from .line_templates import evaluate, write_products
from .line_width import crossval
from .spectra import Spectra, product


def archive_width(objects):
    result = []
    for tic, o in objects.iterrows():
        param = {int(z["transit_id"]): z for z in product(o, "PARAMETERS_RVS_SINGLE")}
        records = {int(z["transit_id"]): z for z in product(o, "SPECTRUM_RVS")}
        for tid in Spectra.load(tic).transit:
            row, sp = param[tid], records[tid]
            value = float(row["vbroad"] or "nan")
            code = int(row["vbroad_invalid_reason"])
            valid = (row["vbroad_validity_flag"] == "true") and np.isfinite(value)
            if valid and code:
                raise ValueError("Valid measurement with nonzero invalidation reason")
            result.append(
                dict(
                    tic=tic,
                    transit_id=tid,
                    valid=valid,
                    invalid_reason=code,
                    vbroad=value,
                    vbroad_error=float(row["vbroad_error"] or "nan"),
                    deblended_ccds=int(sp["deblended_ccds"]),
                    combined_ccds=int(sp["combined_ccds"]),
                    status55=(int(row["radial_velocity_status"]) >> 55) & 1,
                    status56=(int(row["radial_velocity_status"]) >> 56) & 1,
                )
            )
    return pd.DataFrame(result)


def prepare():
    write_csv(archive_width(targets().loc[list(PRIMARY)]), DERIVED / "gaia-width.csv")


def observations(tic, folder):
    p = table("line-powers", folder)
    g = table("gaia-width", DERIVED)
    measurements = p[(p.tic == tic) & (p.window == 300)]
    d = measurements.merge(g[g.tic == tic], on=["tic", "transit_id"], validate="one_to_one")
    if not np.array_equal(d.transit_id.astype("int64"), Spectra.load(tic).transit):
        raise ValueError("Mismatched transits")
    return d


def analyze(folder):
    widths: list[dict] = []
    pairs = []
    products = []
    stats = []
    for tic in PRIMARY:
        d = observations(tic, folder)
        valid = d[d.valid]
        line, D = physics(tic, folder)
        rho = spearmanr(valid.vbroad, valid.width).statistic
        info = dict(tic=tic, rho=rho)
        for field in ("vbroad", "width"):
            for index in (2, 1):
                y = valid[field].to_numpy() ** index
                row = dict(**info, source=field, power=index)
                widths.extend({**row, **out} for out in crossval(valid, y, D / line.K1))
                a = indicators(valid.u.to_numpy(), valid.v.to_numpy())
                stats.append(dict(**row, **compare(y, a, valid.group.to_numpy())))
        pp = table("line-width-pairs", folder)
        by_id = d.set_index("transit_id")
        for rec in pp[pp.tic == tic].itertuples():
            wide, narrow = by_id.loc[rec.wide_id], by_id.loc[rec.narrow_id]
            usable = bool(wide.valid and narrow.valid)
            pairs.append(
                dict(
                    tic=tic,
                    order=rec.order,
                    wide_id=rec.wide_id,
                    narrow_id=rec.narrow_id,
                    wide_valid=wide.valid,
                    narrow_valid=narrow.valid,
                    both_valid=usable,
                    wide_vbroad=wide.vbroad if wide.valid else np.nan,
                    narrow_vbroad=narrow.vbroad if narrow.valid else np.nan,
                    difference=wide.vbroad - narrow.vbroad if usable else np.nan,
                )
            )
        print(tic, len(valid), rho, flush=True)
        products.append(evaluate(tic, "base", d.valid.to_numpy()))
    scores = pd.DataFrame(widths)
    for name, tab in [
        ("gaia-width-scale", scores),
        ("gaia-width-check", pd.DataFrame(stats)),
        ("gaia-width-pairs", pd.DataFrame(pairs)),
    ]:
        write_csv(tab, folder / f"{name}.csv")
    print(
        scores.query("power==2 and model in ['illustration','free','opposite']")[
            ["tic", "source", "model", "ratio", "low", "high", "gain_pct", "improved", "groups"]
        ]
        .round(3)
        .to_string(index=False)
    )
    print(
        pd.DataFrame(pairs)[["tic", "order", "both_valid", "difference"]].round(1).to_string(index=False)
    )
    write_products(products, folder, "valid")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=RESULTS)
    parser.add_argument("--prepare", action="store_true")
    args = parser.parse_args()
    if args.prepare:
        prepare()
    else:
        analyze(args.out)
