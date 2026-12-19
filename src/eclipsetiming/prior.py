"""Record a limited set of catalogue checks for the twelve fields."""

import argparse
import csv
from pathlib import Path

import pandas as pd

from .core import DERIVED, RAW, table, write_csv
from .fetch import get, save
from .infrared import API, objects

# Key column, selected catalogue fields to preserve in addition to the identifier.
TABLES = {
    "J/A+A/670/A75/table1": ("GaiaDR3", "Name NSSmodel binPer Per"),
    "J/A+A/692/A247/table1": ("GaiaDR3", "K0 K1 Kdiff"),
    "J/A+A/692/A247/table4": ("GaiaDR3", "RVsig GmagRVS"),
    "J/ApJS/258/16/tess-ebs": ("TIC", "Per BJD0"),
    "J/ApJS/279/50/table2": ("TIC", "Tmag"),
    "J/ApJS/279/50/table3": ("TIC", "Per"),
    "J/ApJS/279/50/table4": ("TIC", "Per-TESS"),
    "J/A+A/703/A240/table1": ("TIC", "Sector Freqlow Freqhigh"),
    "J/A+A/703/A240/table2": ("TIC", "Sector Freqhigh"),
    "J/A+A/703/A240/table3": ("TIC", "Sector Freqlow Amplow"),
    "I/358/veb": ("Source", "Freq Rank"),
}
VSX = "B/vsx/vsx"


def parse(raw, source):
    text = raw.decode("utf-8", errors="replace")
    if "#ERROR" in text or "#Warning" in text or "truncated" in text.lower():
        raise ValueError(
            [
                s
                for s in text.splitlines()
                if s.startswith(("#ERROR", "#Warning")) or "truncated" in s.lower()
            ]
        )
    if "#Name: " + source.split("/")[0] + "/" not in text:
        raise ValueError(f"Unexpected VizieR response for {source}: {text[-200:]}")
    rows = [line for line in text.splitlines() if line.strip() and not line.startswith("#")]
    if not rows:
        return []
    header = rows[0].split("\t")
    if not any(line.startswith("---") for line in rows[1:3]):
        raise ValueError(f"TSV separator missing for {source}")
    start = next(i for i, line in enumerate(rows) if line.startswith("---")) + 1
    values = []
    for cols in csv.reader(rows[start:], delimiter="\t", quoting=csv.QUOTE_NONE):
        values.append(dict(zip(header, map(str.strip, cols), strict=True)))
    return values


def query(source, download, tag, **kwargs):
    path = RAW / ("prior-" + tag + ".tsv")
    if not path.exists() and download:
        raw = get(API, **{"-source": source, "-out.max": "500", "-out.all": "1", **kwargs})
        parse(raw, source)
        save(path, raw)
    return parse(path.read_bytes(), source)


def run(folder, download):
    stars = objects()
    cross = table("cohort-crosswalk", DERIVED)
    ids = cross[cross.TICID.isin(stars.index)][["TICID", "dr3_source_id"]].drop_duplicates()
    if len(stars) != len(ids) or not ids.TICID.is_unique or not ids.dr3_source_id.is_unique:
        raise ValueError("Check DR3 crosswalk for unresolved fields")
    dr3 = dict(zip(ids.dr3_source_id.astype(str), ids.TICID, strict=True))
    tics = {str(i): i for i in stars.index}
    records = []
    counts = []
    for source, (key, fields) in TABLES.items():
        index = tics if key == "TIC" else dr3
        result = query(source, download, source.replace("/", "-"), **{key: ",".join(sorted(index))})
        found: dict[int, int] = {}
        for row in result:
            tic = index[str(int(row[key]))]
            found[tic] = found.get(tic, 0) + 1
            note = " | ".join(f"{k}={row[k]}" for k in fields.split())
            records.append(dict(tic=tic, source=source, key=key, identifier=row[key], fields=note))
        for i in stars.index:
            counts.append(dict(tic=i, source=source, search=key, rows=found.get(i, 0)))
    for tic, o in stars.iterrows():
        hits = query(
            VSX, download, "vsx-" + str(tic), **{"-c": f"{o.ra:.8f} {o.dec:.8f}", "-c.rs": "10"}
        )
        counts.append(dict(tic=tic, source=VSX, search="10 arcsec", rows=len(hits)))
        for row in hits:
            fields = "Name RAJ2000 DEJ2000 Type Period"
            note = " | ".join(f"{k}={row[k]}" for k in fields.split())
            records.append(dict(tic=tic, source=VSX, key="OID", identifier=row["OID"], fields=note))
    detail = pd.DataFrame(records).sort_values(["tic", "source"], kind="stable")
    stats = pd.DataFrame(counts).sort_values(["tic", "source"], kind="stable")
    print(detail[["tic", "source", "fields"]].to_string(index=False))
    write_csv(detail, folder / "prior-matches.csv")
    write_csv(stats, folder / "prior-counts.csv")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--fetch", action="store_true")
    p.add_argument("--out", type=Path, default=DERIVED)
    args = p.parse_args()
    run(args.out, args.fetch)
