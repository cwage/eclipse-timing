"""Preserve the LAMOST night, nearest fibres and twelve controls chosen by minimum S/N."""

import argparse
import hashlib

import numpy as np
import pandas as pd
from astropy.io import fits

from .core import DERIVED, RESULTS, table, targets, write_csv
from .fetch import get, save
from .hi_archive import save_arrays
from .hi_mrs import ARCHIVE, FIELDS, headers, path_of
from .hi_mrs_data import COLS, FEATURES, FLAGS, RV_KEYS
from .hi_mrs_field import SPECTRAL
from .hi_other import OLDER
from .hi_surveys import NORTH, OBS, read_cone

DIGEST = {
    "hi-north-predictions": "40c08cc12a25d169cd1b17c77b9362b69f8e6b520a90ec39b4744e92157509cc",
    "hi-rvs-shapes": "f9a260d7f9ff5a34a9b42b91227ce38e03bfed899bd7e083a7d3fcda8f6acf0d",
    "hi-north-shapes": "4db1d9465d78d34ccbdf6ade2b30131f41ed4e2de5b849c2053dc6d26e385359",
}
FIELD = OLDER / f"dr12-field-{NORTH}.xml"
KEYS = FIELDS + RV_KEYS + FLAGS + FEATURES + SPECTRAL
NEAR = [1, 2, 4, 5]


def locked_predictions(folder=RESULTS):
    for name, digest in DIGEST.items():
        if hashlib.sha256((folder / f"{name}.csv").read_bytes()).hexdigest() != digest:
            raise ValueError("Northern predictions changed")
    return table("hi-north-shapes", folder)


def field(data):
    df = read_cone(data, KEYS)
    if len(df[df.obsid == str(OBS)]) != 8:
        raise ValueError("Incomplete LAMOST field")
    df = df[(df.planid == "NT020531N760654S01") & (df.spid == "10") & (df.fibertype == "Obj")].copy()
    cols = ["fiberid", "obsid", "coadd", "fibermask", "offsets"]
    df[cols] = df[cols].astype(int)
    df["lmjm"] = df.lmjm.fillna(0).astype(int)
    cols = ["snr", *RV_KEYS, *FLAGS, *FEATURES, *SPECTRAL]
    df[cols] = df[cols].astype(float).replace(-9999.0, np.nan)
    return df


def select(df):
    g = df[(df.coadd == 0) & ~df.fiberid.isin(NEAR + [3]) & (df.offsets == 0)]
    ranks = g.groupby("fiberid").snr.agg(["size", "min"])
    rank = (
        ranks[(ranks["size"] == 6) & (ranks["min"] >= 10.0)].sort_values("min", ascending=False).head(12)
    )
    sel = [3, *NEAR, *rank.index]
    cat = df[df.fiberid.isin(sel)]
    if (
        len(rank) != 12
        or cat.obsid.nunique() != len(sel)
        or not cat.groupby("fiberid").size().eq(8).all()
    ):
        raise ValueError("Control spectra incomplete")
    return cat


def fetch():
    o = targets().loc[NORTH]
    if not FIELD.exists():
        raw = get(ARCHIVE + "medvoservice/conesearch", RA=str(o.ra), DEC=str(o.dec), SR="0.8")
        field(raw)
        save(FIELD, raw)
    for n in sorted(select(field(FIELD.read_bytes())).obsid.unique()):
        p = path_of(n)
        if not p.exists():
            raw = get(ARCHIVE + f"medspectrum/fits/{n}")
            headers(n, raw)
            save(p, raw)


def prepare():
    df = field(FIELD.read_bytes())
    kept = select(df)
    names = table("hi-north-times", DERIVED).lmjm
    arrays = {}
    meta = []
    for n, q in kept.groupby("obsid"):
        fibre = q.fiberid.unique().item()
        path = path_of(n)
        head = headers(n, path.read_bytes())
        if not head[0]["HELIO"] or not head[0]["VACUUM"] or head[0]["FIBERID"] != fibre:
            raise ValueError("Spectrograph or format mismatch")
        if not all(h["NAXIS2"] == 1 and h["TFORM1"] == "4136E" and h["NORM"] == 0 for h in head[3:]):
            raise ValueError("Unexpected individual spectrum dimensions")
        with fits.open(path) as hd:
            for lmjm in names:
                for arm in "BR":
                    h = hd[f"{arm}-{lmjm}"]
                    block = np.array([h.data[k][0] for k in COLS], dtype="<f4")
                    if (
                        block.shape != (4, 4136)
                        or not np.isfinite(block).all()
                        or np.any(np.diff(block[0]) <= 0)
                        or np.any(block[2] < 0)
                    ):
                        raise ValueError(("Invalid data in comparison fibre", fibre))
                    meta.append(
                        dict(
                            fiberid=fibre,
                            lmjm=lmjm,
                            band=arm,
                            quality=head[0]["FIB_MASK"],
                            masked=np.count_nonzero((block[2] <= 0) | (block[3] != 0)),
                        )
                    )
                    arrays[f"{arm}{fibre}_{lmjm}"] = block
    cols = [
        "obsid",
        "fiberid",
        "lmjm",
        "gaia_source_id",
        "coadd",
        "band",
        "snr",
        "fibermask",
        "offsets",
        *RV_KEYS,
        *FLAGS,
        *FEATURES,
        *SPECTRAL,
    ]
    subset = (
        kept[cols]
        .merge(pd.DataFrame(meta), on=["fiberid", "lmjm", "band"], how="left", validate="one_to_one")
        .sort_values(["fiberid", "lmjm", "band"])
    )
    write_csv(subset, DERIVED / "hi-north-spectra.csv")
    stats = df[df.coadd == 0][["obsid", "fiberid", "lmjm", "band", "snr", "fibermask"]].sort_values(
        ["fiberid", "lmjm", "band"]
    )
    write_csv(stats, DERIVED / "hi-north-field.csv")
    save_arrays(DERIVED / "hi-north-spectra.npz", **arrays)
    print(
        subset[subset.fiberid == 3][
            ["band", "lmjm", "rv_b1", "rv_r1", "rv_br1", "snr", "quality", "masked"]
        ].to_string(index=False)
    )


def load():
    with np.load(DERIVED / "hi-north-spectra.npz") as spectra:
        return {k: spectra[k].astype(float) for k in spectra.files}


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--fetch", action="store_true")
    if p.parse_args().fetch:
        fetch()
    else:
        prepare()
