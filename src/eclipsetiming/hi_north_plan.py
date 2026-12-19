"""Freeze the Gaia-only line displacements for the low-signal northern MRS visit."""

import argparse
from pathlib import Path

import numpy as np
import pandas as pd

from .core import DAY, DERIVED, RESULTS, table, targets, write_csv
from .fetch import get, save
from .hi_lamost import epoch
from .hi_mrs import ARCHIVE, arm, headers, path_of, stamp
from .hi_surveys import NORTH, OBS, cone
from .orbit import orbit
from .profile_timing import locked, phase
from .spectra import Spectra


def raw_headers(download=False):
    path = path_of(OBS)
    if not path.exists() and download:
        raw = get(ARCHIVE + f"medspectrum/fits/{OBS}")
        headers(OBS, raw)
        save(path, raw)
    return headers(OBS, path.read_bytes())


def timing():
    h = raw_headers()
    if not h[0]["HELIO"] or not h[0]["VACUUM"]:
        raise ValueError("Unrecognized LAMOST frame")
    hdus = {q["EXTNAME"]: q for q in h[3:]}
    cat = cone(NORTH)
    if (
        len(cat) != 8
        or not cat.obsid.eq(str(OBS)).all()
        or not cat.gaia_source_id.eq(targets().loc[NORTH].source_id).all()
    ):
        raise ValueError("Changed northern match")
    for k, g in cat[cat.coadd.eq("0")].groupby("lmjm"):
        if sorted(g.band) != ["B", "R"] or not g.fibermask.eq("0").all():
            raise ValueError("Unpaired or flagged observation")
        a, b = [hdus[f"{label}-{k}"] for label in "BR"]
        if a["EXPTIME"] != b["EXPTIME"]:
            raise ValueError("Exposure mismatch")
        seconds = a["EXPTIME"]
        tm = stamp(int(k), seconds)
        yield dict(
            obsid=OBS,
            lmjm=int(k),
            utc=tm.isot,
            seconds=seconds,
            signal=g.snr.astype(float).min() >= 10,
            snr_b=float(g.loc[g.band == "B", "snr"].item()),
            snr_r=float(g.loc[g.band == "R", "snr"].item()),
            plate=g.planid.unique().item(),
            fibre=g.fiberid.unique().item(),
            spid=g.spid.unique().item(),
            mask=int(g.fibermask.iloc[0]),
            visit_mask=h[0]["FIB_MASK"],
            **arm(a, "b", tm),
            **arm(b, "r", tm),
        )


def tracks(tic=NORTH):
    p, d = locked(RESULTS)
    q = d[(d.tic == tic) & (d["mask"] == "all") & (d.model == "one")]
    sp = Spectra.load(tic)
    if not np.array_equal(q.transit_id.astype(int), sp.transit):
        raise ValueError("Inconsistent single-star shifts")
    gamma = np.median(sp.v - q.velocity1.to_numpy())
    if tic == NORTH:
        p = pd.concat(
            [p, table("broad-fits", RESULTS), table("trimmed-profiles", RESULTS)], ignore_index=True
        )
    return p[(p.tic == tic) & (p.excluded == -1) & p.model.isin(["one", "outer"])], gamma


def velocities(t, o, p):
    z, v = orbit(o, t)
    phi = phase(t, p, z)
    fast = p.K * np.sin(phi * 2 * np.pi) + p.A * v
    slow = p.B * v
    return fast, slow, phi


def predictions():
    o = targets().loc[NORTH]
    model, gamma = tracks()
    d = table("hi-north-times", DERIVED)
    for row in d.itertuples():
        for label, when in [("lmjm", row.utc), ("blue", row.b_utc), ("red", row.r_utc)]:
            t, solar = epoch(o, when)
            tgrid = t + np.linspace(-0.5, 0.5, 81) * row.seconds / DAY
            for p in model.itertuples():
                fast, slow, phi = velocities(tgrid, o, p)
                a = fast[1::2].mean()
                b = slow[1::2].mean()
                yield dict(
                    obsid=row.obsid,
                    lmjm=row.lmjm,
                    signal=row.signal,
                    midpoint=label,
                    utc=when,
                    btjd=t,
                    solar_kms=solar,
                    mask=p.mask,
                    model=p.model,
                    scale=p.A,
                    phase=phi[40] % 1,
                    gamma=gamma,
                    fast_shift=a,
                    slow_shift=b,
                    span=np.ptp(fast),
                    fast_kms=a + gamma - solar,
                    slow_kms=b + gamma - solar,
                    separation=a - b,
                )


def run(out):
    d = pd.DataFrame(predictions())
    print(d[d.signal & d.midpoint.eq("lmjm")].round(3).to_string(index=False))
    write_csv(d, out / "hi-north-predictions.csv")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out", type=Path, default=RESULTS)
    p.add_argument("--fetch", action="store_true")
    p.add_argument("--prepare", action="store_true")
    args = p.parse_args()
    if args.fetch:
        raw_headers(True)
    elif args.prepare:
        t = pd.DataFrame(timing())
        print(t.to_string(index=False))
        write_csv(t, DERIVED / "hi-north-times.csv")
    else:
        run(args.out)
