"""Read small data subsets from published catalogues without executing their programs."""

import argparse
import csv
import gzip
import hashlib
import io
import zipfile
from pathlib import Path

import pandas as pd

from .core import DERIVED, RAW, write_csv
from .fetch import get, save
from .infrared import objects

ZIP = "triples_v2_reproducibility.zip"
FILES = {
    ZIP: (25149326, "01624b89bd75513af14a92252defa10fb141903edfd4f0e4323739f3ffef4be0"),
    "vetting_catalog_FFI.csv": (
        17707413,
        "363a0658023792ac7d97c41febcef321eebf60787e2c4929be81ecd1336f51a6",
    ),
    "vetting_catalog_2-min.csv": (
        17707413,
        "faccc009528de08fd434bb9db6fcb7398ed56b734df539c753d7440d3e61533b",
    ),
}
BRANCH = "Triplet_Star_Findings_v2/"
RAW_CAT = RAW / "literature"


def fetch(local=None):
    for name, (key, digest) in FILES.items():
        path = RAW_CAT / name
        if not path.exists():
            url = f"https://zenodo.org/api/records/{key}/files/{name}/content"
            data = (local / str(key) / name).read_bytes() if local is not None else get(url)
            if hashlib.sha256(data).hexdigest() != digest:
                raise ValueError("Zenodo product differs from the publication snapshot")
            save(path, data)
            del data


def archive(z, member):
    data = z.read(BRANCH + member)
    if member.endswith(".gz"):
        data = gzip.decompress(data)
    return pd.read_csv(io.BytesIO(data), dtype={"source_id": str}, float_precision="round_trip")


def roberts(folder):
    mapping = objects()
    id_map = dict(zip(mapping.source_id, mapping.index, strict=True))
    with zipfile.ZipFile(RAW_CAT / ZIP) as z:
        tested = archive(z, "catalogues/all_tested_1839.csv")
        selected = archive(z, "catalogues/candidate_catalogue_520.csv")
        sectors = archive(z, "inputs/legacy/data/tess_sector_timings.csv.gz")
        source = archive(z, "inputs/legacy/data/cht_vetted.csv.gz").drop_duplicates("source_id")
    if (
        len(tested) != 1839
        or len(selected) != 520
        or not tested.source_id.is_unique
        or set(selected.source_id) != set(tested.loc[tested.selected, "source_id"])
    ):
        raise ValueError("Unexpected catalogue version")
    check = []
    for key, tic in id_map.items():
        a = source[source.source_id == key]
        b = tested[tested.source_id == key]
        n = sectors[sectors.source_id == key]
        check.append(
            dict(
                tic=tic,
                source_id=key,
                in_parent=bool(len(a)),
                sectors=len(n),
                tested=len(b) > 0,
                selected=key in set(selected.source_id),
                initial_days=a.iloc[0].Peb if len(a) else None,
            )
        )
    row = sectors[sectors.source_id.isin(id_map)].copy()
    row.insert(0, "tic", row.source_id.map(id_map))
    overlap = tested[tested.source_id.isin(id_map)].drop(columns=["chis_phase", "A_phase_s"]).copy()
    overlap.insert(0, "tic", overlap.source_id.map(id_map))
    totals = []
    # Only count potentially exposed IDs and rows. The source label alone proves no bias.
    for first in (99, 100):
        use = sectors[(sectors.src == "qlp") & sectors.sector.between(first, 104)]
        for name, accept in [
            ("tested", tested),
            ("selected", tested[tested.selected]),
            ("stable", tested[tested.timing_stability_subset]),
        ]:
            hits = use[use.source_id.isin(accept.source_id)]
            totals.append(
                dict(
                    first_sector=first,
                    last_sector=104,
                    sample=name,
                    total=len(accept),
                    ids=hits.source_id.nunique(),
                    rows=len(hits),
                )
            )
    print(pd.DataFrame(totals).to_string(index=False))
    write_csv(pd.DataFrame(check), folder / "roberts-overlap.csv")
    write_csv(row, folder / "roberts-sectors.csv")
    # Retain all the digits in the inputs to the repetition experiment.
    high = row.loc[:, ["tic", "sector", "tmid", "oc_d", "err_d", "n"]].copy()
    high["initial_days"] = high.tic.map(pd.DataFrame(check).set_index("tic").initial_days)
    for col in ["tmid", "oc_d", "err_d", "initial_days"]:
        high[col] = high[col].map(lambda x: format(x, ".17g"))
    write_csv(high, folder / "roberts-input.csv")
    write_csv(overlap, folder / "roberts-tested.csv")
    write_csv(pd.DataFrame(totals), folder / "roberts-exposure.csv")


def exominer(folder):
    ids = set(objects().index)
    records = []
    for kind in ("FFI", "2-min"):
        with (RAW_CAT / f"vetting_catalog_{kind}.csv").open() as f:
            reader = csv.DictReader(line for line in f if not line.startswith("#"))
            for row in reader:
                if int(row["target_id"]) in ids:
                    records.append(
                        dict(
                            tic=int(row["target_id"]),
                            sample=kind,
                            run=row["sector_run"],
                            number=row["tce_plnt_num"],
                            period_days=row["tce_period"],
                            epoch_btjd=row["tce_time0bt"],
                            label=row["model_label"],
                            reference=row["DV summary report"],
                        )
                    )
    write_csv(pd.DataFrame(records), folder / "exominer.csv")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--fetch", action="store_true")
    p.add_argument("--local", type=Path)
    p.add_argument("--out", type=Path, default=DERIVED)
    a = p.parse_args()
    if a.fetch:
        fetch(a.local)
    else:
        roberts(a.out)
        exominer(a.out)
