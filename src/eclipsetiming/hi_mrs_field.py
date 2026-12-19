"""Compare other fibres in the same LAMOST spectrograph and exposures."""

import argparse
from pathlib import Path
from xml.etree import ElementTree

import numpy as np
import pandas as pd
from astropy.io import fits

from .core import DERIVED, RESULTS, table, write_csv
from .fetch import get, save
from .hi_archive import save_arrays
from .hi_fetch import DEC, RA, SOURCE, TIC
from .hi_mrs import ARCHIVE, FIELDS, catalog, headers, path_of
from .hi_mrs_data import COLS
from .hi_other import OLDER

CONE = OLDER / f"dr12-field-{TIC}.xml"
RV = ["rv_br1", "rv_b1", "rv_r1", "rv_lasp1"]
SPECTRAL = "teff_lasp logg_lasp feh_lasp vsini_lasp vsini_lasp_err".split()
KEYS = FIELDS + RV + ["rv_br_flag", "rv_b_flag", "rv_r_flag"] + SPECTRAL
NREF = 12


def field(data):
    root = ElementTree.fromstring(data)
    if [
        k.attrib.get("value")
        for k in root.findall(".//{*}INFO")
        if k.attrib.get("name") == "QUERY_STATUS"
    ] != ["OK"]:
        raise ValueError("LAMOST cone incomplete")
    names = [k.attrib["name"] for k in root.findall(".//{*}FIELD")]
    df = pd.DataFrame(
        [
            {k: v.text for k, v in zip(names, t.findall("{*}TD"), strict=True) if k in KEYS}
            for t in root.findall(".//{*}TR")
        ]
    )
    if len(df[df.gaia_source_id == SOURCE]) != len(catalog()):
        raise ValueError("Missing target exposures in field query")
    return df


def candidates(cat):
    times = table("hi-mrs-times", DERIVED)
    ids = times.loc[times.signal, "lmjm"].astype(str)
    use = cat[
        (cat.coadd == "0")
        & (cat.spid == "11")
        & cat.lmjm.isin(ids)
        & (cat.gaia_source_id != SOURCE)
        & (cat.fibertype == "Obj")
        & (cat.offsets == "0")
    ].copy()
    use["snr"] = use.snr.astype(float)
    use["fibre"] = use.fiberid.astype(int)
    choices = []
    for (f, source), g in use.groupby(["fibre", "gaia_source_id"]):
        if (
            len(g) == 2 * len(ids)
            and g.groupby("band").lmjm.nunique().to_dict() == {"B": len(ids), "R": len(ids)}
            and g.snr.min() >= 10
            and source
            and int(source) > 0
        ):
            choices.append((f, g.snr.min(), g.snr.median(), source))
    rank = pd.DataFrame(choices, columns=["fibre", "minimum", "median", "source"]).sort_values(
        ["minimum", "fibre"], ascending=[False, True]
    )
    ref = use[use.fibre.isin(rank.fibre.head(NREF))]
    if ref.gaia_source_id.nunique() < 3 or ref.groupby("fibre").gaia_source_id.nunique().max() > 1:
        raise ValueError("Not enough consistent controls")
    return rank, ref.sort_values(["fibre", "lmjm", "band"])


def fetch(include=True):
    if not CONE.exists():
        data = get(ARCHIVE + "medvoservice/conesearch", RA=str(RA), DEC=str(DEC), SR="0.70")
        field(data)
        save(CONE, data)
    raw = field(CONE.read_bytes())
    rank, ref = candidates(raw)
    print("Total", len(raw), "sufficient coverage", len(rank))
    print(rank.iloc[:NREF, :3].to_string(index=False))
    if include:
        for obsid in sorted(ref.obsid.astype(int).unique()):
            path = path_of(obsid)
            if not path.is_file():
                raw = get(ARCHIVE + f"medspectrum/fits/{obsid}")
                headers(obsid, raw)
                save(path, raw)


def prepare():
    catalogues = field(CONE.read_bytes())
    _, ref = candidates(catalogues)
    obsids = table("hi-mrs-times", DERIVED).query("signal").obsid.unique()
    ids = set(ref.obsid) | set(map(str, obsids))
    pars = catalogues[
        (catalogues.coadd == "1") & (catalogues.band == "B") & catalogues.obsid.isin(ids)
    ].copy()
    if len(pars) != len(ids):
        raise ValueError("Missing LAMOST visit parameters")
    pars[SPECTRAL] = pars[SPECTRAL].astype(float).replace(-9999.0, np.nan)
    write_csv(pars.sort_values("obsid")[["obsid", "fiberid", *SPECTRAL]], DERIVED / "hi-mrs-lasp.csv")
    ref = ref.copy()
    ref[RV] = ref[RV].astype(float).replace(-9999.0, np.nan)
    ref["obsid"] = ref.obsid.astype(int)
    ref["lmjm"] = ref.lmjm.astype(int)
    info = ref[
        [
            "obsid",
            "lmjm",
            "gaia_source_id",
            "fibre",
            "band",
            "ra",
            "dec",
            "fibermask",
            "snr",
            "bad_b",
            "bad_r",
            "rv_br_flag",
            "rv_b_flag",
            "rv_r_flag",
            *RV,
        ]
    ].copy()
    info = info.rename(columns={"gaia_source_id": "source_id"})
    data = {}
    times = table("hi-mrs-times", DERIVED).set_index("lmjm")
    for n, group in ref.groupby("obsid"):
        path = path_of(n)
        h = headers(n, path.read_bytes())
        if (
            not h[0]["HELIO"]
            or not h[0]["VACUUM"]
            or any(
                x["NAXIS2"] != 1 or not all(int(x[f"TFORM{i}"][:-1]) == 4136 for i in range(1, 6))
                for x in h[3:]
            )
        ):
            raise ValueError("Changed MRS grid")
        with fits.open(path) as hd:
            for row in group.itertuples():
                unit = hd[f"{row.band}-{row.lmjm}"]
                if unit.header["EXPTIME"] != times.loc[row.lmjm, "seconds"]:
                    raise ValueError("Different exposure length")
                info.loc[row.Index, "date_obs"] = unit.header["DATE-OBS"]
                data[f"f{row.fibre}_{row.band}{row.lmjm}"] = np.array(
                    [unit.data[k][0] for k in COLS], dtype="<f4"
                )
    write_csv(info, DERIVED / "hi-mrs-field.csv")
    save_arrays(DERIVED / "hi-mrs-field.npz", **data)


def velocities(info):
    rows = []
    for (f, k), g in info.groupby(["fibre", "lmjm"]):
        if (g[RV].nunique() > 1).any():
            raise ValueError("Different velocities between arms")
        rows.append(dict(fibre=f, lmjm=k, **g[RV].mean().to_dict()))
    return pd.DataFrame(rows)


def ensemble(info, obs):
    ref = velocities(info)
    for col in RV:
        matrix = ref.pivot(index="fibre", columns="lmjm", values=col)
        matrix = matrix.dropna()
        if len(matrix) < 4:
            raise ValueError("Few complete velocity series")
        # Only differences are estimable. Each fibre is centred separately.
        a = matrix.sub(matrix.mean(axis=1), axis="index")
        med = a.median(axis=0)
        for k, dv in med.items():
            row = obs[obs.lmjm == k].iloc[0]
            yield dict(
                lmjm=k,
                obsid=row.obsid,
                metric=col,
                count=len(matrix),
                median=dv,
                scatter=1.4826 * (a[k] - dv).abs().median(),
                min_omit=min(a[k].drop(f).median() for f in a.index),
                max_omit=max(a[k].drop(f).median() for f in a.index),
                predicted=row.helio_mean_kms,
                measured=row[col],
                adjusted=row[col] - dv,
            )


def changes(info, obs):
    ref = velocities(info)
    for col in RV:
        matrix = ref.pivot(index="fibre", columns="lmjm", values=col)
        for n, g in obs.groupby("obsid"):
            a, b = g.sort_values("lmjm").iloc[[0, -1]].to_dict("records")
            v = (matrix[b["lmjm"]] - matrix[a["lmjm"]]).dropna()
            yield dict(
                obsid=n,
                metric=col,
                controls=len(v),
                predicted=b["helio_mean_kms"] - a["helio_mean_kms"],
                measured=b[col] - a[col],
                median=v.median(),
                scatter=1.4826 * (v - v.median()).abs().median(),
                low=v.min(),
                high=v.max(),
                corrected=b[col] - a[col] - v.median(),
            )


def run(out):
    info = table("hi-mrs-field", DERIVED)
    obs = table("hi-mrs-exposures", RESULTS)
    zero = pd.DataFrame(ensemble(info, obs))
    span = pd.DataFrame(changes(info, obs))
    print(zero.query("metric=='rv_br1'").round(2).to_string(index=False))
    print(span.round(2).to_string(index=False))
    write_csv(zero, out / "hi-mrs-field-zero.csv")
    write_csv(span, out / "hi-mrs-field-change.csv")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--fetch", action="store_true")
    p.add_argument("--cone", action="store_true")
    p.add_argument("--prepare", action="store_true")
    p.add_argument("--out", type=Path, default=RESULTS)
    args = p.parse_args()
    if args.fetch or args.cone:
        fetch(args.fetch)
    elif args.prepare:
        prepare()
    else:
        run(args.out)
