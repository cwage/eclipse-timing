"""Check Gaia's separate double-line product using a known positive control."""

import argparse
import io

import pandas as pd

from .core import DERIVED, targets, write_csv
from .fetch import GAIA, get, rows, save
from .hi_other import OLDER
from .spectra import product

CONTROL = "10618984517597696"


def parameters(raw, source):
    if not raw:
        return 0
    g = pd.read_csv(io.BytesIO(raw), dtype={"source_id": str, "transit_id": str})
    if (
        not {"radial_velocity_primary", "radial_velocity_secondary"} <= set(g.columns)
        or not g.source_id.eq(source).all()
        or not g.transit_id.is_unique
    ):
        raise ValueError("Unexpected double-line response")
    return len(g)


def run(download):
    flag = OLDER / "sb2-control.csv"
    if download and not flag.is_file():
        value = rows(
            f"SELECT source_id,solution_type FROM gaiadr4.nss_two_body_orbit WHERE source_id={CONTROL}"
        )
        save(flag, value)
    confirmed = pd.read_csv(flag, dtype={"source_id": str})
    if not (confirmed.source_id.eq(CONTROL) & confirmed.solution_type.eq("SB2")).any():
        raise ValueError("Missing double-line control")
    ids = [("control", CONTROL)] + [(str(tic), s.source_id) for tic, s in targets().iterrows()]
    report = []
    for tic, source in ids:
        name = OLDER / f"dr4-double-{source}.csv"
        if download and not name.is_file():
            value = get(
                GAIA,
                ID=source,
                RELEASE="Gaia DR4",
                FORMAT="csv",
                RETRIEVAL_TYPE="EPOCH_PARAMETERS_RVS_DOUBLE",
                DATA_STRUCTURE="DATAMODEL_GAIA",
            )
            n = parameters(value, source)
            if not n and source == CONTROL:
                raise ValueError("No rows for positive control")
            # A successful request for a source with no rows returns an empty CSV.
            save(name, value)
        count = parameters(name.read_bytes(), source)
        if source == CONTROL and count == 0:
            raise ValueError("Positive control failed")
        data = product(targets().loc[int(tic)], "PARAMETERS_RVS_SINGLE") if source != CONTROL else None
        report.append(
            dict(
                tic=tic,
                source_id=source,
                double_visits=count,
                single_visits=len(data) if data else None,
                double_flag=sum(x["rv_assumed_sb2"] == "true" for x in data) if data else None,
                emission=sum(x["emission_lines"] == "true" for x in data) if data else None,
            )
        )
    if not download:
        d = pd.DataFrame(report)
        print(d.to_string(index=False))
        write_csv(d, DERIVED / "hi-doubles.csv")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--fetch", action="store_true")
    run(p.parse_args().fetch)
