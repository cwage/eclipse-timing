"""Test a file's clock on the same FFI sequence and measure QLP eclipse times on both axes."""

import argparse
import io
import json
import re
from pathlib import Path

import numpy as np
import pandas as pd
from astropy.coordinates import SkyCoord
from astropy.io import fits

from .cohort_fetch import MAST
from .cohort_pixels import forecasts
from .core import BJD0, DAY, DERIVED, RAW, RESULTS, cutout, table, targets, write_csv
from .fetch import get, save
from .tess import barycentric, fit_window, windows

TIC = 364112579
ARCHIVE = "https://archive.stsci.edu/hlsps/"


def stars():
    return pd.concat([targets(), forecasts().loc[[TIC]]])


def sample():
    old = table("visits", DERIVED)
    cohort = table("cohort-visits", DERIVED)
    all_visits = pd.concat([old, cohort[cohort.tic == TIC]], ignore_index=True)
    return all_visits[(all_visits.status == "used") & (all_visits.sector >= 56)]


def listings(download=False):
    file = RAW / "qlp-query.json"
    if not file.exists() and download:
        request = dict(
            service="Mast.Caom.Filtered",
            format="json",
            pagesize=5000,
            page=1,
            params=dict(
                columns="obsid,target_name,dataURL",
                filters=[
                    dict(paramName="provenance_name", values=["QLP"]),
                    dict(paramName="target_name", values=list(map(str, stars().index))),
                ],
            ),
        )
        raw = get(MAST + "invoke", post=True, request=json.dumps(request))
        check = json.loads(raw)
        if check["status"] != "COMPLETE" or check["paging"]["pagesFiltered"] > 1:
            raise ValueError("Incomplete QLP query")
        save(file, raw)
    index = {}
    for record in json.loads(file.read_bytes())["data"]:
        uri = record["dataURL"]
        seg = re.fullmatch(
            r"mast:HLSP/(qlp/s(\d+)/[\d/]+/hlsp_qlp_tess_ffi_s(\d+)-(\d+)_tess_v\d+_llc.fits)", uri
        )
        if seg is None or seg[2] != seg[3] or int(seg[4]) != int(record["target_name"]):
            raise ValueError("Bad QLP identifier")
        key = int(seg[4]), int(seg[2])
        if key in index:
            raise ValueError("Duplicate QLP observation")
        index[key] = seg[1]
    return index


def fetch():
    index = listings(True)
    for r in sample().itertuples():
        path = index.get((r.tic, r.sector))
        if path is None:
            print(r.tic, r.sector, "No QLP product")
            continue
        out = RAW / Path(path).name
        if not out.exists():
            raw = get(ARCHIVE + path)
            h = fits.getheader(io.BytesIO(raw))
            if any(
                h[k] != v
                for k, v in [
                    ("TICID", r.tic),
                    ("SECTOR", r.sector),
                    ("CAMERA", r.camera),
                    ("CCD", r.ccd),
                ]
            ):
                raise ValueError("Wrong QLP file")
            save(out, raw)


def associate(space, qlp_cadence, interval=200.0):
    """Match frame indices, without assuming that the potentially wrong timestamps are close."""
    elapsed = (space - space[0]) * DAY / interval
    ffi = np.rint(elapsed).astype(int)
    relative = qlp_cadence.astype("int64") - int(qlp_cadence[0])
    if (
        not np.isfinite(space).all()
        or np.max(abs(elapsed - ffi)) > 0.02
        or np.any(np.diff(ffi) <= 0)
        or np.any(np.diff(relative) <= 0)
        or relative[-1] != ffi[-1]
    ):
        raise ValueError("Unequal QLP/TESScut frame baselines or irregular spacing")
    picks = np.searchsorted(ffi, relative)
    if not np.array_equal(ffi[picks], relative):
        raise ValueError("QLP cadence is absent from TESScut")
    return picks


def measurements(r, o, path):
    with fits.open(RAW / Path(path).name) as source, fits.open(cutout(r.tic, r.sector)) as det:
        for key, expected in [
            ("TICID", r.tic),
            ("SECTOR", r.sector),
            ("CAMERA", r.camera),
            ("CCD", r.ccd),
        ]:
            if source[0].header[key] != expected or (key != "TICID" and det[0].header[key] != expected):
                raise ValueError(key)
        for header in (source[1].header, det[1].header):
            if (
                header["TIMESYS"] != "TDB"
                or header["BJDREFI"] != BJD0
                or abs(header["TIMEDEL"] * DAY - 200.0) > 0.001
            ):
                raise ValueError("Unsupported QLP time convention")
        d = det[1].data
        q = source[1].data
        space = d["TIME"].astype(float) - d["TIMECORR"].astype(float)
        frame = associate(space, q["CADENCENO"])
        calibrated = barycentric(r.sector, d, SkyCoord(o.ra, o.dec, unit="deg"))
        good = q["QUALITY"] == 0
        values = np.column_stack(
            [
                q["CADENCENO"],
                q["ORBITID"],
                space[frame],
                q["TIME"],
                calibrated[frame],
                good,
                q["SAP_FLUX"],
                q["DET_FLUX"],
            ]
        )
        if not np.isfinite(values[:, :5]).all() or min(np.diff(values[:, 3])) <= 0:
            raise ValueError("Unexpected QLP times")
        return values, len(space)


def prepare(folder):
    index = listings()
    spoc = table("pipeline-index", DERIVED).dropna(subset=["key"])
    spoc = spoc[spoc.kind == "ffi"].set_index(["tic", "sector"])
    value = {}
    cadences = {}
    reports = []
    for r in sample().itertuples():
        path = index.get((r.tic, r.sector))
        row = dict(tic=r.tic, sector=r.sector, uri=path, ffi_count=r.total)
        if path is not None:
            data, n = measurements(r, stars().loc[r.tic], path)
            if n != r.total:
                raise ValueError("Frame count changed")
            row.update(matches=len(data), absent=n - len(data))
            value[f"t{r.tic}_s{r.sector}"] = data
            if (r.tic, r.sector) in spoc.index:
                file = RAW / Path(spoc.loc[(r.tic, r.sector), "key"]).name
                with fits.open(file) as h:
                    v = h[1].data
                    ok = (v["QUALITY"] == 0) & np.isfinite(v["TIME"])
                    cadences[f"t{r.tic}_s{r.sector}"] = v["CADENCENO"][ok].astype("int64")
        reports.append(row)
    write_csv(pd.DataFrame(reports), folder / "qlp-index.csv")
    check_archive(folder / "qlp.npz", value)
    check_archive(folder / "spoc-cadences.npz", cadences)


def check_archive(archive, value):
    if not archive.exists():
        with archive.open("xb") as stream:
            np.savez_compressed(stream, **value)
    else:
        with np.load(archive, allow_pickle=False) as z:
            if set(z.files) != set(value) or any(
                not np.array_equal(z[k], v, equal_nan=True) for k, v in value.items()
            ):
                raise ValueError("QLP product changed")


def locate(t, times):
    right = np.minimum(np.searchsorted(times, t), len(times) - 1)
    left = np.maximum(0, right - 1)
    pick = np.where(abs(times[right] - t) < abs(times[left] - t), right, left)
    if len(np.unique(pick)) != len(pick):
        raise ValueError("Ambiguous timestamp alignment")
    return pick


def compare(o, key, data, custom, pipeline, cadences):
    """Isolate timing and flux effects by changing one column at a time."""
    number, obs, space, q, t, quality, sap, det = data.T
    delta = (q - t) * DAY
    frame = dict(
        n=len(q),
        orbits=" ".join(map(str, np.unique(obs.astype(int)))),
        min_s=min(delta),
        median_s=np.median(delta),
        max_s=max(delta),
        qlp_span_s=np.ptp(q - space) * DAY,
        target_span_s=np.ptp(t - space) * DAY,
    )
    if key + "_ffi" in pipeline:
        spoc = pipeline[key + "_ffi"][:, 0]
        if len(cadences) != len(spoc) or not np.all(np.diff(cadences) > 0):
            raise ValueError("SPOC row mismatch")
        matched, idx, other = np.intersect1d(number, cadences, assume_unique=True, return_indices=True)
        if len(matched) < len(spoc) * 0.98:
            raise ValueError("Check the SPOC cadence sequence")
        difference = (spoc[other] - t[idx]) * DAY
        frame.update(
            spoc_n=len(matched),
            spoc_missing=len(spoc) - len(matched),
            spoc_median_s=np.median(difference),
            spoc_max_abs_s=np.max(abs(difference)),
        )
    else:
        frame.update(spoc_n=0)
    own = custom[key + "_series" if o.name == TIC else key]
    indices = locate(own[:, 0], t)
    if np.max(abs(own[:, 0] - t[indices])) * DAY > 0.0001:
        raise ValueError("Different TESS times for matched pixels")
    flux = np.full(len(t), np.nan)
    flux[indices] = own[:, 1]
    records = []
    for label, raw in [("sap", sap), ("det", det)]:
        use = (quality == 1) & np.isfinite(flux) & np.isfinite(raw)
        use &= np.abs(raw / np.median(raw[use]) - 1) < 0.25
        if not use.any():
            raise ValueError("Missing QLP flux")
        frame[label + "_n"] = use.sum()
        our_y = flux[use] / np.median(flux[use]) - 1
        y = raw[use] / np.median(raw[use]) - 1
        phase = (q[use] - o.epoch_btjd) / o.inner_days
        dt = np.median(np.diff(t[use])) / o.inner_days
        for cycle, i, a in windows(o, t[use]):
            if cycle % 1 != 0:
                continue
            offsets = []
            for x, f in [(a, our_y), (a, y), (phase[i] - cycle, y)]:
                d = fit_window(x, f[i], o.sigma_phase, dt, 2)[0]
                offsets.append(d * DAY * o.inner_days)
            own_s, retimed, native = offsets
            records.append(
                dict(
                    series=label,
                    cycle=cycle,
                    points=len(i),
                    custom_s=own_s,
                    qlp_s=native,
                    retimed_s=retimed,
                    clock_s=native - retimed,
                    flux_s=retimed - own_s,
                    near_clock_s=delta[use][i[np.argmin(abs(a))]],
                    bound=max(map(abs, offsets)) > 0.01999 * DAY * o.inner_days,
                )
            )
    return frame, records


def run(folder):
    rows = []
    events: list[dict] = []
    objects = stars()
    with (
        np.load(DERIVED / "qlp.npz", allow_pickle=False) as q,
        np.load(DERIVED / "spoc-cadences.npz", allow_pickle=False) as cad,
        np.load(DERIVED / "curves.npz", allow_pickle=False) as main,
        np.load(DERIVED / "pipeline.npz", allow_pickle=False) as spoc,
        np.load(DERIVED / "cohort-pixels.npz", allow_pickle=False) as more,
    ):
        for r in sample().itertuples():
            key = f"t{r.tic}_s{r.sector}"
            if key not in q:
                continue
            props = dict(tic=r.tic, sector=r.sector, camera=r.camera, ccd=r.ccd)
            obs, measured = compare(
                objects.loc[r.tic], key, q[key], more if r.tic == TIC else main, spoc, cad.get(key)
            )
            rows.append(dict(**props, **obs))
            events.extend(dict(**props, **m) for m in measured)
    timing = pd.DataFrame(rows)
    detail = pd.DataFrame(events)
    med = (
        detail.groupby(["tic", "sector", "series"])
        .agg(
            n=("cycle", "size"),
            bounds=("bound", "sum"),
            custom_s=("custom_s", "median"),
            qlp_s=("qlp_s", "median"),
            retimed_s=("retimed_s", "median"),
            clock_s=("clock_s", "median"),
            flux_s=("flux_s", "median"),
            median_abs_flux_s=("flux_s", lambda z: np.median(abs(z))),
            max_clock_discrepancy_s=(
                "near_clock_s",
                lambda z: max(abs(z - detail.loc[z.index, "clock_s"])),
            ),
        )
        .reset_index()
    )
    print(
        timing[["tic", "sector", "ccd", "median_s", "spoc_median_s", "spoc_max_abs_s"]]
        .round(4)
        .to_string(index=False)
    )
    print(med[med.sector >= 99].round(2).to_string(index=False))
    write_csv(timing, folder / "qlp-clock.csv")
    write_csv(med, folder / "qlp-eclipses.csv")
    write_csv(detail, folder / "qlp-events.csv")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--fetch", action="store_true")
    p.add_argument("--prepare", action="store_true")
    p.add_argument("--out", type=Path)
    args = p.parse_args()
    if args.fetch:
        fetch()
    if args.prepare:
        prepare(args.out or DERIVED)
    if not (args.fetch or args.prepare):
        run(args.out or RESULTS)
