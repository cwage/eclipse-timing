"""Use simultaneously observed stars to check shared spectral residuals in LAMOST."""

import argparse
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.ndimage import gaussian_filter1d

from .core import DERIVED, RESULTS, C, table, write_csv
from .hi_mrs_controls import GRID
from .hi_mrs_field import velocities
from .hi_mrs_search import blocks, context, curve, get_spectra, search, subsets
from .hi_rvs_search import PREDICTION


def reference_set(info):
    measured = velocities(info)
    with np.load(DERIVED / "hi-mrs-field.npz") as archive:
        all_data = {k: archive[k].astype(float) for k in archive.files}
    for fibre, g in measured.groupby("fibre"):
        prefix = f"f{fibre}_"
        spectra = {k[len(prefix) :]: a for k, a in all_data.items() if k.startswith(prefix)}
        if max(np.count_nonzero(a[3]) for a in spectra.values()) > 100:
            continue
        yield fibre, g.sort_values("lmjm"), spectra


def response(refs, obs, arm):
    # Heliocentric grid in the instrument band, before shifting into any stellar rest frame.
    ends = {"B": (4910, 5370), "R": (6310, 6810)}
    start, stop = C * np.log(ends[arm])
    grid = np.arange(start, stop, 8.0)
    parts = []
    for _, _, spectra in refs:
        fluxes = []
        for k in obs.lmjm:
            w, f, iv, bad = spectra[f"{arm}{k}"]
            v = C * np.log(w)
            ok = (iv > 0) & (bad == 0) & (f > 0)
            vals = np.interp(grid, v[ok], f[ok])
            continuum = gaussian_filter1d(vals, 600 / 8)
            fluxes.append(vals / continuum)
        y = np.array(fluxes)
        parts.append(y / y.mean(axis=0) - 1)
    # Equal-star median removes isolated outliers. A second independently
    # selected subset leaves only the half with highest minimum S/N.
    median = np.median(parts, axis=0)
    return grid, median - median.mean(axis=0)


def adjusted(obs, data, refs, scale=1.0):
    copies = {k: a.copy() for k, a in data.items()}
    for arm in "BR":
        grid, common = response(refs, obs, arm)
        for k, row in enumerate(obs.itertuples()):
            a = copies[f"{arm}{row.lmjm}"]
            corr = np.interp(C * np.log(a[0]), grid, common[k], left=0, right=0)
            if np.max(np.abs(corr)) > 0.3:
                raise ValueError("Check field estimates")
            a[1] /= 1 + scale * corr
    return copies


def measure(frame, data, label):
    groups = list(blocks(frame, data))
    if len(groups) != 14 or min(len(b.grid) for b in groups) < 50:
        raise ValueError("Few wavelength samples")
    st = search(frame, groups, ks=GRID)
    idx = np.flatnonzero(GRID == PREDICTION).item()
    for arm, sel in subsets(groups):
        frac, score = curve(st, sel)
        yield dict(
            case=label,
            arm=arm,
            k=GRID[score.argmax()],
            peak=score.max(),
            score=score[idx],
            strength_pct=frac[idx] * 100,
            positive=(st[sel, idx, 0] > 0).sum(),
            blocks=sel.sum(),
        )


def run(out):
    obs = context()
    data = get_spectra()
    info = table("hi-mrs-field", DERIVED)
    refs = list(reference_set(info))
    cut = (
        info.loc[info.fibre.isin([item[0] for item in refs])]
        .groupby("fibre")
        .snr.min()
        .nlargest(len(refs) // 2)
        .index
    )
    rows = list(measure(obs, data, "unchanged"))
    for label, ref, scale in [
        ("all", refs, 1.0),
        ("half", refs, 0.5),
        ("bright", [r for r in refs if r[0] in cut], 1.0),
    ]:
        rows.extend(measure(obs, adjusted(obs, data, ref, scale), label))
    # Search exactly the same predicted secondary velocities in other fibres.
    # Each control is first aligned on its own catalogue velocity.
    for fibre, v, other in refs:
        if not np.array_equal(v.lmjm, obs.lmjm):
            raise ValueError("Mismatched comparison epochs")
        frame = obs.copy()
        frame["B"] = frame["R"] = v.rv_lasp1.to_numpy()
        rows.extend(measure(frame, other, "fibre_" + str(fibre)))
    results = pd.DataFrame(rows)
    print(
        results.pivot(index="case", columns="arm", values=["k", "peak", "score", "strength_pct"])
        .round(2)
        .to_string()
    )
    write_csv(results, out / "hi-mrs-response.csv")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out", type=Path, default=RESULTS)
    run(p.parse_args().out)
