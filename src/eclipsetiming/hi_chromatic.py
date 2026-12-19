"""Colour change in Gaia transits selected using only the TESS clock and shape."""

import argparse
from pathlib import Path

import numpy as np
import pandas as pd

from .core import DERIVED, PRIMARY, RESULTS, table, targets, write_csv
from .ground import predict_phases
from .hi_colour_epochs import BANDS
from .timing import trapezoid


def coverage(o):
    d = table("hi-colour-epochs", DERIVED)
    d = d[d.tic == o.name].sort_values("g_btjd").reset_index(drop=True)
    c = table("hi-crowding", DERIVED)
    c = c[c.tic == o.name].copy()
    c["key"] = c.kind + "=" + c.source_id
    keys = c.groupby("transit_id").key.agg(lambda k: " ".join(sorted(k)))
    d["blend"] = d.transit_id.map(keys).fillna("no_entry")
    d["issue"] = d.xp_issue | (((d.bp_flags | d.rp_flags) & (2 + 8 + 32 + 256 + 8192)) != 0)
    d["source_outlier"] = ((d.bp_flags | d.rp_flags) & 128) != 0
    d["usable"] = ~d.issue
    for band in BANDS:
        d["usable"] &= (
            (d[band + "_flux"] > 0) & (d[band + "_flux_error"] > 0) & d[band + "_btjd"].notna()
        )
    phase = predict_phases(o, d.g_btjd.to_numpy(), table("events", DERIVED))[1]
    d["phase"] = phase - np.rint(phase)
    d["widths"] = d.phase / o.sigma_phase
    d["deep"] = abs(d.widths) <= 2
    d["control"] = (abs(d.widths) > 3) & (abs(d.phase) < 0.5 - 3 * o.sigma_phase)
    d["matched"] = d.blend.isin(d.loc[d.deep & d.usable, "blend"])
    return d


def shape(d, o, method):
    if method == "gaussian":
        return np.exp(-0.5 * d.widths.to_numpy() ** 2)
    q = table("inner-lag-pooled", RESULTS)
    q = q[(q.tic == o.name) & (q.degree == 2)]
    return trapezoid(d.phase.to_numpy(), q.deep_flat.median(), q.deep_edge.median(), 1.0e-5)


def baseline(d, option):
    use = (d.control & d.usable).to_numpy()
    if option == "matched":
        use &= d.matched.to_numpy()
    if use.sum() < 3:
        raise ValueError("Insufficient colour comparisons")
    phase = 2 * np.pi * d.phase.to_numpy()
    x = np.column_stack(
        [np.ones(len(d)), np.sin(phase), np.cos(phase), np.sin(2 * phase), np.cos(2 * phase)]
    )
    f = d[[k + "_flux" for k in BANDS]].to_numpy()
    if option == "wave":
        if np.linalg.matrix_rank(x[use]) < 5:
            raise ValueError("No baseline solution")
        pred = np.exp(x @ np.linalg.lstsq(x[use], np.log(f[use]), rcond=None)[0])
    else:
        pred = np.median(f[use], axis=0)
    depths = 100 * (1 - f / pred)
    return use, depths


def contrast(w, loss):
    if np.dot(w, w) < 0.025:
        raise ValueError("No eclipse leverage")
    g, bp, rp = w @ loss / (w @ w)
    return dict(g=g, bp=bp, rp=rp, red_excess=rp - bp, bp_over_rp=bp / rp if rp > 0 else np.nan)


def compare(d, o, option, method):
    used, depths = baseline(d, option)
    x = shape(d, o, method)
    which = (d.deep & d.usable).to_numpy()
    rows = []
    diff = depths[:, 2] - depths[:, 1]
    for index in [-1, *np.where(which)[0]]:
        keep = which & (np.arange(len(d)) != index)
        if np.sum(x[keep] ** 2) < 0.025:
            continue
        r = contrast(x[keep], depths[keep])
        a = diff[used]
        # Draw as many ordinary visits as in the dip. This is a scale comparison,
        # not a significance test. Use identical visit weights for all three bands.
        rng = np.random.default_rng(198065)
        weights = x[keep] / (x[keep] @ x[keep])
        null = rng.choice(a, size=(20000, len(weights))) @ weights
        lo, hi = np.quantile(null, [0.025, 0.975])
        rows.append(
            dict(
                tic=o.name,
                baseline=option,
                shape=method,
                n=keep.sum(),
                controls=used.sum(),
                omitted=d.transit_id.iloc[index] if index >= 0 else "full",
                q025=lo,
                q975=hi,
                min_control=a.min(),
                max_control=a.max(),
                **r,
            )
        )
    return rows


def run(out):
    frames = []
    rows = []
    for tic, o in targets().iterrows():
        d = coverage(o)
        for option in ["wave", "constant", "matched"]:
            if option == "matched" and (d.matched & d.usable & d.control).sum() < 3:
                continue
            use, depth = baseline(d, option)
            for j, band in enumerate(BANDS):
                d[option + "_" + band] = depth[:, j]
            d[option + "_red_excess"] = depth[:, 2] - depth[:, 1]
            if tic in PRIMARY:
                for method in ["tess", "gaussian"]:
                    rows.extend(compare(d, o, option, method))
        if tic in PRIMARY:
            d["tess"] = shape(d, o, "tess")
        frames.append(d)
    v = pd.concat(frames, ignore_index=True)
    r = pd.DataFrame(rows)
    print(r[(r["shape"] == "tess") & (r.omitted == "full")].round(4).to_string(index=False))
    write_csv(v, out / "hi-colour-visits.csv")
    write_csv(r, out / "hi-colour-depths.csv")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out", type=Path, default=RESULTS)
    run(p.parse_args().out)
