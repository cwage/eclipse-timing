"""Can the remaining dates or the eclipse clock predict the unusual line widths?"""

import argparse
from dataclasses import replace
from pathlib import Path

import numpy as np
import pandas as pd
from astropy.time import Time
from scipy.stats import rankdata

from .core import BJD0, DAY, DERIVED, PRIMARY, RESULTS, table, targets, write_csv
from .gaia_profiles import evaluate_series, fit, forecast, inputs
from .orbit import orbit
from .physical import SOLAR
from .profile_timing import broadening
from .spectra import clock, product, search
from .velocity_clock import score

TIC = PRIMARY[1]


def prepare():
    flags = table("gaia-width", DERIVED)
    records = []
    for tic in PRIMARY:
        rows = product(targets().loc[tic], "PARAMETERS_RVS_SINGLE")
        for item in rows:
            tid = item["transit_id"]
            g = flags[(flags.tic == tic) & (flags.transit_id == tid)]
            if g.empty:
                continue
            status = int(item["outlier_status"])
            if status not in (0, 2, 8):
                raise ValueError("Recheck Gaia outlier codes")
            records.append(
                dict(
                    tic=tic,
                    transit_id=tid,
                    outlier_status=status,
                    width_outlier=status == 2,
                    ccf_outlier=status == 8,
                    sb2=item["rv_assumed_sb2"] == "true",
                    snr=float(item["expected_sig_to_noise"]),
                    velocity=float(item["radial_velocity"]),
                    velocity_error=float(item["radial_velocity_error"]),
                    emission=item["emission_lines"] == "true",
                )
            )
    data = flags.merge(pd.DataFrame(records), on=["tic", "transit_id"], validate="one_to_one")
    if len(data) != len(flags):
        raise ValueError("Missing measurement")
    write_csv(data, DERIVED / "width-quality.csv")


def ranks(x):
    return rankdata(-abs(x), method="min")


def geometry(o, t, marked, folder):
    q, v, A = clock(o, t, table("events", DERIVED))
    u = -np.sin(q)
    mass = table("mass-examples", folder)
    rows = []
    examples = []
    for m in mass[(mass.tic == o.name) & (mass.direction == "same")].itertuples():
        relative = (2 * np.pi * SOLAR * m.assumed_pair_solar / (o.inner_days * DAY)) ** (1 / 3)
        D = A / m.fraction_mass
        for j in range(1, 11):
            ratio = j / 10
            k = relative * ratio / (1 + ratio)
            summary = dict(pair_suns=m.assumed_pair_solar, ratio=ratio, K=k, D=D)
            for key, scale in (("actual", D), ("reversed", -D), ("short", 0.0)):
                sep = k * u + scale * v
                ranking = ranks(sep)
                summary[key + "_worst_rank"] = max(ranking[marked])
                summary[key + "_in_three"] = sum(ranking[marked] <= 3)
                if key == "actual":
                    examples.append(ranking)
            rows.append(summary)
    return pd.DataFrame(rows), np.stack(examples)


def remaining(data, keep, repeat):
    sample = data.subset(keep)
    if repeat:
        new = 1 / search(sample.t, sample.velocity)[0]
        sample = replace(sample, peak=new, origin=sample.t.mean(), span=np.ptp(sample.t))
    test = replace(data, peak=sample.peak, origin=sample.origin, span=sample.span)
    q, b = fit(sample, "outer")
    shifts, _ = forecast(test, "outer", q, b)
    gap = shifts[0, :, 0] - shifts[1, :, 0]
    return sample, gap


def analyze(folder):
    o = targets().loc[TIC]
    d = inputs(TIC, True)
    qa = table("width-quality", DERIVED)
    a = qa[(qa.tic == TIC) & qa.valid].copy()
    if not np.array_equal(a.transit_id.astype("int64"), d.ids):
        raise ValueError("Mismatched transits")
    marked = a.width_outlier.to_numpy()
    if marked.sum() != 3:
        raise ValueError("Unexpected number of flagged measurements")
    mass, mat = geometry(o, d.t, marked, folder)
    _, v = orbit(o, d.t)
    a["btjd"] = d.t
    a["date_tdb"] = Time(d.t + BJD0, format="jd", scale="tdb").strftime("%Y-%m-%d")
    a["v"] = v
    a["measured_rank"] = ranks(a.vbroad.to_numpy())
    a["best_rank_tess"] = mat.min(axis=0)
    a["worst_rank_tess"] = mat.max(axis=0)
    a["top_three_examples"] = (mat <= 3).sum(axis=0)
    widths = table("profile-width-predictions", folder)
    initial = widths[
        (widths.tic == TIC)
        & (widths["mask"] == "valid")
        & (widths.model == "outer")
        & (widths.power == 2)
    ]
    if not np.array_equal(a.transit_id, initial.transit_id):
        raise ValueError("Missing original block")
    a["held_block_gap"] = initial.gap.to_numpy()
    a["held_block_rank"] = ranks(initial.gap.to_numpy())
    _, same = remaining(d, ~marked, False)
    sample, blind = remaining(d, ~marked, True)
    a["kept_peak_rank"] = ranks(same)
    a["reselected_gap"] = blind
    a["reselected_rank"] = ranks(blind)
    obs, speeds = evaluate_series(TIC, sample, True)
    fits = pd.DataFrame(obs).assign(mask="unflagged")
    predictions = pd.DataFrame(speeds).assign(mask="unflagged")
    predictions["transit_id"] = predictions.transit_id.astype(str)
    stats, _ = broadening(fits, predictions)
    event = table("events", DERIVED)
    timings = []
    for p in fits[fits.excluded == -1].itertuples():
        for secondary in (False, True):
            row, _ = score(o, event, p.A, p.model, secondary)
            timings.append(row)
    for key, frame in [
        ("ranks", a),
        ("geometry", mass),
        ("fits", fits),
        ("widths", stats),
        ("timing", pd.DataFrame(timings)),
    ]:
        write_csv(frame, folder / f"broad-{key}.csv")
    print(
        a[marked][
            [
                "date_tdb",
                "vbroad",
                "held_block_rank",
                "kept_peak_rank",
                "reselected_rank",
                "best_rank_tess",
                "worst_rank_tess",
                "top_three_examples",
            ]
        ].to_string(index=False)
    )
    print(mass[["actual_in_three", "reversed_in_three", "short_in_three"]].apply(pd.Series.value_counts))
    print(stats.query("model=='outer' and power==2 and comparison=='outer'"))
    print(pd.DataFrame(timings)[["source", "kind", "gaia_rms_s", "improved"]])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=RESULTS)
    parser.add_argument("--prepare", action="store_true")
    args = parser.parse_args()
    if args.prepare:
        prepare()
    else:
        analyze(args.out)
