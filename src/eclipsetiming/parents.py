"""Reconstruct the 3,182-row cohort, including the Gaia joins, directly from public sources."""

import argparse
import csv
import hashlib
import io
from pathlib import Path

import pandas as pd

from .archives import RAW_CAT
from .cohort_fetch import ARCHIVES, IDENT, join_parent
from .core import DERIVED, write_csv
from .fetch import get, rows, save

SNAPSHOT = {
    13145789: (
        "PPM_AFstars_NewVar_R3.csv",
        "8159d4f8b7694fb60fde8c80032dc6d15200af06857f4b36b403162bc9a65047",
    ),
    18342591: (
        "tars_table_2.csv.zip",
        "488f4b15c622d83a55a694cce886789ca47931cf4f10aa7afe881ec28a9983fc",
    ),
    19917941: (
        "tars_table_2.csv.zip",
        "5f774c42d440516c3a679d288fe60f4877d6cd695019e93127bbe704b38d4df6",
    ),
    25397634: ("Tab1.csv", "21c5b92cde00cd44e375967ebb23d008cd6a99be9fbb81817e45bcf66a26323b"),
    25402338: (
        "EB_Pul_Catalogz_Full.csv",
        "7812642e8dde35fd9f7a96a66e4565dc650fcd749eefdd304dd43e8e5a87d9e0",
    ),
}


def path(record):
    return RAW_CAT / f"{record}-{SNAPSHOT[record][0]}"


def fetch(local=None):
    for record, (name, digest) in SNAPSHOT.items():
        out = path(record)
        if not out.exists():
            if local:
                data = (local / str(record) / name).read_bytes()
            else:
                data = get(f"https://zenodo.org/api/records/{record}/files/{name}/content")
            if hashlib.sha256(data).hexdigest() != digest:
                raise ValueError(f"Catalogue version changed {name}")
            save(out, data)
            del data
    sample(True)


def sample(download=False):
    data = pd.read_csv(path(25397634), dtype={"dr4_source_id": str, "dr3_source_id": str})
    use = (
        (data.survey == "TESS")
        & (data.period > 100)
        & (data.rotation_period_days < 1.5)
        & (data.phot_g_mean_mag < 12)
    )
    targets = data[use].rename(columns={"dr4_source_id": "source_id"})
    ids = sorted(set(targets.source_id))
    if len(ids) != 3111 or len(targets) != 3182 or not all(x.isdigit() for x in ids):
        raise ValueError("Selection changed")
    batches = []
    for i in range(0, len(ids), 340):
        part = ids[i : i + 340]
        file = RAW_CAT / f"gaia-part-{i:04d}.csv"
        if download and not file.exists():
            q = f"""SELECT g.source_id,g.ra,g.dec,g.phot_variable_best_class,
            v.std_dev_rv,v.std_dev_over_rms_err_rv,v.num_selected_rv,e.frequency AS eb_freq
            FROM gaiadr4.gaia_source AS g
            LEFT OUTER JOIN gaiadr4.vari_rad_vel_statistics AS v ON g.source_id=v.source_id
            LEFT OUTER JOIN gaiadr4.vari_eclipsing_binary AS e ON g.source_id=e.source_id
            WHERE g.source_id IN ({",".join(part)}) ORDER BY g.source_id"""
            raw = rows(q)
        else:
            raw = file.read_bytes()
        # Match the original peer search's pandas numeric conversion before its CSV export.
        matched = pd.read_csv(io.BytesIO(raw), dtype=str)
        for key in matched.columns.difference(["source_id", "phot_variable_best_class"]):
            matched[key] = pd.to_numeric(matched[key])
        if len(matched) != len(part) or set(matched.source_id) != set(part):
            raise ValueError(f"Gaia row missing {file}")
        if not file.exists():
            save(file, raw)
        batches.append(matched)
    joined = targets.merge(pd.concat(batches, ignore_index=True), on="source_id", validate="m:1")
    joined["eclipse_flag"] = (joined.phot_variable_best_class == "ECL") | joined.eb_freq.notna()
    print(f"Public table {len(data)} rows, {len(targets)} pass, {len(ids)} sources")
    return joined


def earlier(folder):
    keep = []
    with path(25402338).open(encoding="utf8", errors="replace") as stream:
        for r in csv.reader(stream, skipinitialspace=True):
            if not r or r[0].strip() != "TIC 135422623":
                continue
            if len(r) != 8 or r[2].strip() != "6146711624986284928":
                raise ValueError("Mismatched prior identity")
            keep.append(
                dict(
                    tic=135422623,
                    source_id=r[2].strip(),
                    name=r[1].strip(),
                    ra=r[3].strip(),
                    dec=r[4].strip(),
                    label=r[6].strip(),
                    reference=r[7].strip(),
                )
            )
    if len(keep) != 1:
        raise ValueError("Expected one catalogue entry")
    write_csv(pd.DataFrame(keep), folder / "zhou-135422623.csv")


def legacy(folder):
    from .infrared import objects

    candidates = objects()
    names = {f"TIC {k}": k for k in candidates.index}
    ids = (
        pd.read_csv(folder / "cohort-crosswalk.csv", dtype=IDENT)
        .drop_duplicates("TICID")
        .set_index("TICID")
    )
    found = []
    with path(13145789).open(encoding="utf8", errors="replace") as stream:
        for r in csv.reader(
            (line for line in stream if not line.startswith("#")), skipinitialspace=True
        ):
            if not r or r[0].strip() not in names:
                continue
            tic = names[r[0].strip()]
            if r[3].strip() != ids.loc[str(tic), "dr3_source_id"]:
                raise ValueError("Mismatched TIC and Gaia DR3")
            found.append(
                dict(
                    tic=tic,
                    ppm=r[1].strip(),
                    identifier=r[2].strip(),
                    dr3_source_id=r[3].strip(),
                    ra_j2000=r[4].strip(),
                    dec_j2000=r[5].strip(),
                    label=r[-1].strip(),
                )
            )
    write_csv(pd.DataFrame(found), folder / "zhou-2024.csv")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--fetch", action="store_true")
    p.add_argument("--local", type=Path)
    p.add_argument("--out", type=Path, default=DERIVED)
    a = p.parse_args()
    if a.fetch:
        fetch(a.local)
    else:
        earlier(a.out)
        join_parent(sample(), {record: path(record) for record in ARCHIVES}, a.out)
        legacy(a.out)
