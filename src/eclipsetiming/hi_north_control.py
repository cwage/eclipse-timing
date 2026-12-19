"""Test for wavelength errors and contamination using the surrounding LAMOST fibres."""

import argparse
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.ndimage import gaussian_filter1d

from .core import DERIVED, RESULTS, C, table, write_csv
from .hi_north_data import NEAR, load
from .hi_north_fit import measurements, search, spikes
from .hi_photosphere import library


def best(temp):
    avail = [
        (abs(t - temp), k)
        for (t, g, z), k in library().items()
        if z == 0 and 3800 <= t <= 8400 and g >= 4
    ]
    return min(avail)[1]


def local_profiles(d, arrays):
    visit = d[(d.coadd == 1) & (d.band == "B")].set_index("fiberid")
    for s in d[(d.coadd == 0) & (d.fiberid != 3)].itertuples():
        arm = s.band
        t = visit.loc[s.fiberid, "teff_lasp"]
        model = best(t if np.isfinite(t) else 6000)
        q = arrays[f"{arm}{s.fiberid}_{s.lmjm}"]
        chosen = s.fiberid not in NEAR
        row = dict(
            fibre=s.fiberid,
            mos=chosen,
            arm=arm,
            lmjm=s.lmjm,
            snr=s.snr,
            flag=s.quality,
            model=model,
            temp=t,
            lasp=s.rv_lasp1,
            raw=getattr(s, f"rv_{arm.lower()}0"),
            catalogue=getattr(s, f"rv_{arm.lower()}1"),
            combined=visit.loc[s.fiberid, "rv_lasp1"],
            spikes=int(spikes(q, 6).sum()),
        )
        if s.snr >= 3:
            # Cool, high-S/N comparison stars can have real inter-line peaks
            # above the local-median threshold. Keep the original masks for
            # the comparison spectra, and use both reductions on the target.
            p = measurements(q, arm, s.lmjm)
            rr = search([p], model)
            row.update(rr)
        yield row


def offsets(d):
    for (arm, lmjm), g in d[d.mos].groupby(["arm", "lmjm"]):
        for ref in ("raw", "catalogue", "combined", "lasp"):
            for subset, v in [("all", g), ("correlated", g[g["corr"] > 0.35])]:
                z = (v.velocity - v[ref]).dropna()
                mid = z.median()
                yield dict(
                    arm=arm,
                    lmjm=lmjm,
                    reference=ref,
                    selection=subset,
                    n=len(z),
                    shift=mid,
                    mad=1.4826 * np.median(abs(z - mid)),
                    small=(abs(z - mid) < 5).sum(),
                )


def neighbour(p, arr):
    # Use the neighbour's actual measured line pattern. Remove bad samples first.
    w, y, iv, mask = arr
    good = (iv > 0) & (mask == 0)
    if good.sum() < 300:
        return None
    x = C * np.log(w)
    f = np.interp(x, x[good], y[good])
    local = gaussian_filter1d(f, 600 / np.median(np.diff(x)))
    if np.min(local) <= 0:
        return None
    return p.project(np.interp(p.x, x, 1 - f / local))


def neighbours(d, arrays):
    for s in d[(d.fiberid == 3) & (d.coadd == 0)].itertuples():
        k = s.lmjm
        q = arrays[f"{s.band}3_{k}"]
        p = measurements(q, s.band, k, limit=6)
        for f in d.fiberid.unique():
            if f == 3:
                continue
            ref = arrays[f"{s.band}{f}_{k}"]
            z = neighbour(p, ref)
            if z is None:
                continue
            zz = z @ z
            yield dict(
                arm=s.band,
                lmjm=k,
                fibre=f,
                near=f in NEAR,
                median_counts_ratio=np.median(ref[1]) / np.median(q[1]),
                projected=(p.y @ z) / zz,
                score=p.y @ z / np.sqrt(zz),
                correlation=np.corrcoef(z, p.y)[0, 1],
            )


def run(out):
    d = table("hi-north-spectra", DERIVED)
    arrays = load()
    fits = pd.DataFrame(local_profiles(d, arrays))
    zero = pd.DataFrame(offsets(fits))
    others = pd.DataFrame(neighbours(d, arrays))
    print(
        zero.query("reference=='catalogue' and selection=='correlated'").round(2).to_string(index=False)
    )
    print(others.query("fibre==2").round(2).to_string(index=False))
    write_csv(fits, out / "hi-north-controls.csv")
    write_csv(zero, out / "hi-north-offsets.csv")
    write_csv(others, out / "hi-north-neighbours.csv")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out", type=Path, default=RESULTS)
    run(p.parse_args().out)
