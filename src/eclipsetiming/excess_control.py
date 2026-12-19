"""Check other apertures and pointing information at the largest residuals, with no clipping of the peaks."""

import argparse
from pathlib import Path

import numpy as np
import pandas as pd
from astropy.io import fits

from .core import DERIVED, RAW, RESULTS, table, write_csv
from .excess import SAMPLE, TIC, model, other_cycles, reference, turns
from .excess_pixels import contrast, local, selected
from .orbit import solve
from .qlp import check_archive
from .roberts_data import products


def prepare(folder):
    data = {}
    paths = table("qlp-index", DERIVED)
    with np.load(DERIVED / "qlp.npz", allow_pickle=False) as series:
        for p in paths[paths.tic == TIC].itertuples():
            fits_data = fits.getdata(RAW / Path(p.uri).name)
            q = series[f"t{TIC}_s{p.sector}"]
            if not np.array_equal(q[:, 0], fits_data["CADENCENO"]):
                raise ValueError("Bad QLP match")
            keep = q[:, 5] == 1
            keys = ["SAP_FLUX", "DET_FLUX_SML", "DET_FLUX_LAG", "SAP_X", "SAP_Y", "SAP_BKG"]
            data[f"q{p.sector}"] = np.column_stack([q[:, 4]] + [fits_data[k] for k in keys])[keep]
    for s, path, _ in products():
        if s not in (66, 67):
            continue
        d = fits.getdata(path)
        fields = ["TIME", "SAP_FLUX", "PDCSAP_FLUX", "POS_CORR1", "POS_CORR2", "SAP_BKG"]
        data[f"f{s}"] = np.column_stack([d[k] for k in fields])[d["QUALITY"] == 0]
    check_archive(folder / "excess-controls.npz", data)


def fit_controls(t, raw, xyb, m, btjd):
    # Fit the relation on the rest of this sector, after removing matching phases.
    keep = np.isfinite(raw) & np.isfinite(xyb).all(axis=1) & np.isfinite(t)
    y = raw[keep]
    t = t[keep]
    z = xyb[keep]
    q = turns(t, m)
    plan = other_cycles(q, np.median(np.diff(q)), np.arange(len(t)))
    dev = (y - reference(y, plan)) * 1.0e3 / np.median(y)
    train = abs(t - btjd) > 0.20
    center, side = local(t, btjd)
    n = int(center.sum())
    if n < 5 or side.sum() < 18 or min(np.sum(side & (t < btjd)), np.sum(side & (t > btjd))) < 6:
        return dict(n=n)
    med = np.median(z[train], axis=0)
    std = 1.4826 * np.median(abs(z[train] - med), axis=0)
    if np.min(std) <= 0:
        raise ValueError("No position information")
    x1, x2, sky = ((z - med) / std).T
    x = np.column_stack([np.ones(len(t)), x1, x2, sky, x1 * x2, x1**2, x2**2])
    train = train & (np.maximum.reduce([abs(x1), abs(x2), abs(sky)]) < 6)
    for _ in range(3):
        coeff = solve(x[train], dev[train])
        r = dev - x @ coeff
        train = train & (abs(r) < 6 * 1.4826 * np.median(abs(r[train] - np.median(r[train]))))
    step = np.hypot(*np.diff(z[:, :2], axis=0).T)
    cont = np.diff(t) < 1.5 * SAMPLE
    near = center[1:] | center[:-1]
    largest = step[near & cont].max()
    xx, yy, bb = [contrast(t, v, btjd) for v in z.T]
    return dict(
        n=n,
        light_ppt=contrast(t, dev, btjd),
        control_ppt=contrast(t, r, btjd),
        delta_x=xx,
        delta_y=yy,
        distance_pix=np.hypot(xx, yy),
        max_step_pix=largest,
        step_percentile=100 * np.mean(step[cont] <= largest),
        delta_bkg=bb,
        train=train.sum(),
    )


def analyze(folder):
    m = model(folder)
    checks = []
    with np.load(DERIVED / "excess-controls.npz", allow_pickle=False) as data:
        for p in selected(folder).itertuples():
            for key, names in [
                ("f", ["spoc_sap", "spoc_pdcsap"]),
                ("q", ["qlp_sap", "qlp_small", "qlp_large"]),
            ]:
                product = f"{key}{p.sector}"
                if product not in data:
                    continue
                block = data[product]
                for j, name in enumerate(names, 1):
                    x = fit_controls(block[:, 0], block[:, j], block[:, -3:], m, p.btjd)
                    checks.append(dict(tic=TIC, sector=p.sector, sign=p.sign, kind=name, **x))
    report = pd.DataFrame(checks)
    print(
        report[(report.sign == 1) & report.sector.isin([66, 100, 103])].round(4).to_string(index=False)
    )
    write_csv(report, folder / "excess-controls.csv")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path)
    parser.add_argument("--prepare", action="store_true")
    a = parser.parse_args()
    if a.prepare:
        prepare(a.out or DERIVED)
    else:
        analyze(a.out or RESULTS)
