"""Compare the independent TESS pipeline reductions of the same observing visits."""

import argparse
import io
import json
from pathlib import Path
from xml.etree import ElementTree

import numpy as np
import pandas as pd
from astropy.io import fits

from .core import BJD0, DAY, DERIVED, PRIMARY, RAW, RESULTS, table, targets, write_csv
from .fetch import get, save
from .orbit import design, rms, solve, summaries
from .tess import measure
from .timing import groups, validate

BUCKET = "https://stpubdata.s3.amazonaws.com/"
INDEX = RAW / "pipeline-index.csv"


def snapshot():
    # The AWS mirror stops at S81. The MAST release table extends through S86.
    index = table("pipeline-index", RAW)
    for row in index[(index.kind == "ffi") & index.sector.between(82, 86)].itertuples():
        t = f"{row.tic:016d}"
        s = f"s{row.sector:04d}"
        obj = f"{t[:4]}/{t[4:8]}/{t[8:12]}/{t[-4:]}"
        index.loc[row.Index, "key"] = (
            f"https://archive.stsci.edu/hlsps/tess-spoc/{s}/target/{obj}/"
            f"hlsp_tess-spoc_tess_phot_{t}-{s}_tess_v1_lc.fits"
        )
    return index


def key(tic, sector, kind):
    root = "tess/public/tid" if kind == "target" else "mast/hlsp/tess-spoc"
    sub = "target/" if kind == "ffi" else ""
    parts = f"{tic:016d}"
    d = "/".join(parts[i : i + 4] for i in range(0, 16, 4))
    prefix = f"{root}/s{sector:04d}/{sub}{d}/"
    data = get(
        BUCKET, post=False, **{"list-type": 2, "prefix": prefix, "delimiter": "/", "max-keys": 200}
    )
    found = ElementTree.fromstring(data)
    if found.findtext("{*}IsTruncated") != "false":
        raise ValueError("Incomplete listing")
    choices = sorted(
        a.text
        for a in found.iter()
        if a.tag.endswith("}Key")
        and a.text
        and a.text.endswith(("_lc.fits", "-s_lc.fits"))
        and "fast-lc" not in a.text
    )
    if len(choices) > 1:
        print("Choosing last of", choices)
    return choices[-1] if choices else ""


def fetch():
    if not INDEX.exists():
        if (DERIVED / "pipeline-index.csv").exists():
            index = table("pipeline-index", DERIVED)
            index.loc[index.key.str.startswith("https://", na=False), "key"] = np.nan
        else:
            rows = []
            for tic in targets().index:
                product = json.loads((RAW / f"sectors-{tic}.json").read_text())["results"]
                for sector in sorted({int(x["sector"]) for x in product}):
                    for kind in ["target", "ffi"]:
                        url = key(tic, sector, kind)
                        rows.append(dict(tic=tic, sector=sector, kind=kind, key=url))
                        if url:
                            print(tic, sector, kind, url.split("/")[-1], flush=True)
            index = pd.DataFrame(rows)
        write_csv(index, INDEX)
    for obs in snapshot().dropna(subset=["key"]).itertuples():
        path = RAW / obs.key.split("/")[-1]
        if path.exists():
            continue
        raw = get(obs.key if obs.key.startswith("https://") else BUCKET + obs.key)
        header = fits.getheader(io.BytesIO(raw))
        if int(header["TICID"]) != obs.tic or int(header["SECTOR"]) != obs.sector:
            raise ValueError("SPOC source or sector mismatch")
        save(path, raw)


def prepare(folder):
    data = []
    for obs in snapshot().dropna(subset=["key"]).itertuples():
        with fits.open(RAW / obs.key.split("/")[-1]) as h:
            head, d = h[1].header, h[1].data
            if head["TIMESYS"] != "TDB" or head["BJDREFI"] != BJD0 or head["TIMEPIXR"] != 0.5:
                raise ValueError("Wrong time standard")
            good = (d["QUALITY"] == 0) & np.isfinite(d["TIME"])
            block = np.column_stack(
                (d["TIME"][good], d["SAP_FLUX"][good], d["PDCSAP_FLUX"][good])
            ).astype(float)
        data.append((f"t{obs.tic}_s{obs.sector}_{obs.kind}", block))
    archive = folder / "pipeline.npz"
    if not archive.exists():
        with archive.open("xb") as stream:
            np.savez_compressed(stream, allow_pickle=False, **dict(data))
    else:
        with np.load(archive, allow_pickle=False) as z:
            for k, arr in data:
                if not np.array_equal(arr, z[k], equal_nan=True):
                    raise ValueError(k)
    write_csv(snapshot(), folder / "pipeline-index.csv")


def run(folder):
    stars = targets()
    ref = table("events", DERIVED)
    rows = []
    with np.load(DERIVED / "pipeline.npz", allow_pickle=False) as archive:
        for obs in table("pipeline-index", DERIVED).dropna(subset=["key"]).itertuples():
            tic, sec = obs.tic, obs.sector
            o = stars.loc[tic]
            t, a, b = archive[f"t{tic}_s{sec}_{obs.kind}"].T
            s = summaries(ref, tic)
            for name, y in [("sap", a), ("pdcsap", b)]:
                mask = np.isfinite(y) & (abs(y / np.nanmedian(y) - 1) < 0.25)
                if mask.sum() < 7:
                    continue
                dt = np.median(np.diff(t[mask]))
                events = pd.DataFrame(
                    [r for r, _, _ in measure(o, t[mask], y[mask], dt, primary_only=True)]
                )
                if events.empty:
                    continue
                earlier = ref[(ref.tic == tic) & (ref.sector == sec)]
                common = events.merge(earlier, on="cycle", suffixes=("", "_ref"), validate="one_to_one")
                diffs = common.offset_s - common.offset_s_ref
                original = s.offset.get(sec, np.nan)
                special = (
                    events[events.cycle == 1886] if tic == PRIMARY[0] and sec == 100 else pd.DataFrame()
                )
                rows.append(
                    dict(
                        tic=tic,
                        sector=sec,
                        kind=obs.kind,
                        flux=name,
                        cadence_s=dt * DAY,
                        kept=mask.sum(),
                        n=len(events),
                        cycle=events.cycle.median(),
                        offset_s=events.offset_s.median(),
                        custom_s=original,
                        change_s=events.offset_s.median() - original,
                        overlap=len(common),
                        median_delta_s=diffs.median(),
                        median_abs_delta_s=diffs.abs().median(),
                        cycle1886_s=special.offset_s.iloc[0] if len(special) else np.nan,
                    )
                )
    all_rows = pd.DataFrame(rows)
    report = []
    forecasts = []
    for (tic, kind, flux), frame in all_rows.groupby(["tic", "kind", "flux"]):
        o = stars.loc[tic]
        d = frame.sort_values("cycle")
        g = groups(o, d.cycle.to_numpy())
        row = dict(
            tic=tic,
            kind=kind,
            flux=flux,
            sectors=len(d),
            groups=len(np.unique(g)),
            max_median_change_s=d.change_s.abs().max(),
            median_abs_change_s=d.change_s.abs().median(),
        )
        if tic in PRIMARY and len(np.unique(g)) >= 5:
            x = design(o, d.cycle)
            y = d.offset_s.to_numpy()
            row.update(
                scale=solve(x, y)[2],
                fixed_rms_s=rms(validate(x[:, :2], y, g)),
                gaia_rms_s=rms(validate(x, y, g)),
            )
        if tic == PRIMARY[0]:
            # These six early sectors are all that SPOC supplied here. Transfer a single fit
            # to both later TESScut visits. No timing of the later two goes into either clock.
            if set(d.sector) != {11, 12, 38, 39, 65, 66}:
                raise ValueError("Recheck the original SPOC training sample")
            s = summaries(ref, tic)
            test = s[~s.index.isin(d.sector)]
            x = design(o, d.cycle)
            pred = design(o, test.cycle)
            for count in (2, 3):
                b = solve(x[:, :count], d.offset_s.to_numpy())
                for sector, offset in zip(test.index, pred[:, :count] @ b, strict=True):
                    observed = test.loc[sector, "offset"]
                    forecasts.append(
                        dict(
                            tic=tic,
                            product=kind,
                            flux=flux,
                            model="linear" if count == 2 else "orbit",
                            training=len(d),
                            sector=sector,
                            observed_s=observed,
                            predicted_s=offset,
                            error_s=observed - offset,
                        )
                    )
        report.append(row)
    print(pd.DataFrame(report).round(2).to_string(index=False))
    print(pd.DataFrame(forecasts).round(2).to_string(index=False))
    write_csv(all_rows, folder / "pipeline-sectors.csv")
    write_csv(pd.DataFrame(report), folder / "pipeline.csv")
    write_csv(pd.DataFrame(forecasts), folder / "pipeline-transfer.csv")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--fetch", action="store_true")
    p.add_argument("--prepare", action="store_true")
    p.add_argument("--out", type=Path, default=RESULTS)
    args = p.parse_args()
    if args.fetch:
        fetch()
    elif args.prepare:
        prepare(DERIVED)
    else:
        run(args.out)
