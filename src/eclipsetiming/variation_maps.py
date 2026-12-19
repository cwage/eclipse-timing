"""Localize extra frequencies in TIC 289095474 using the original pixel time series."""

import argparse
from pathlib import Path

import numpy as np
import pandas as pd
from astropy.io import fits

from .core import DAY, DERIVED, RAW, RESULTS, cutout, table, targets, write_csv
from .ground import predict_phases
from .orbit import rms, summaries
from .oscillation import TIC, basis, corrected, search, sincos
from .tess import centroid, extract, measure


def pointing(t, sector, sky):
    entries = table("pipeline-index", DERIVED)
    obj = entries[(entries.tic == TIC) & (entries.sector == sector) & (entries.kind == "ffi")].iloc[0]
    with fits.open(RAW / Path(obj.key).name) as h:
        d = h[1].data
        ok = (d["QUALITY"] == 0) & np.isfinite(d["TIME"])
        epochs = d["TIME"][ok].astype(float)
        systematics = np.column_stack([d[k][ok] for k in ("POS_CORR1", "POS_CORR2", "SAP_BKG")]).astype(
            float
        )
    left = np.clip(np.searchsorted(epochs, t) - 1, 0, len(epochs) - 2)
    match = left + (abs(epochs[left + 1] - t) < abs(epochs[left] - t))
    keep = (abs(epochs[match] - t) * DAY < 10) & np.isfinite(systematics[match]).all(axis=1)
    if len(set(match[keep])) != sum(keep):
        raise ValueError("Ambiguous pointing match")
    raw = np.column_stack((systematics[match[keep]], sky[keep]))
    x, y, b, s = ((raw - np.mean(raw, axis=0)) / np.std(raw, axis=0)).T
    return keep, np.column_stack((x, y, x * x, x * y, y * y, b, s))


def maps(o, events, sector, frequency, motion=False):
    header = fits.getheader(cutout(TIC, sector), 2)
    if (header["NAXIS1"], header["NAXIS2"]) != (13, 13):
        raise ValueError("Unexpected field size")
    _, data = extract(TIC, sector, o)
    if data is None:
        raise ValueError("Target missing")
    ix = data.use[:, 0]
    t, flux, pixels = data.t[ix], data.flux[ix], data.pixels[ix]
    q = predict_phases(o, t, events)[1]
    # Estimate both quadratures simultaneously with the orbital template and trend.
    sky = data.sky[ix]
    extra = np.empty((len(t), 0))
    if motion:
        use, extra = pointing(t, sector, sky)
        t, flux, pixels, q, sky = t[use], flux[use], pixels[use], q[use], sky[use]
    mat = np.column_stack([basis(t, q, 25), extra, sincos(t, frequency)])
    operator = np.linalg.pinv(mat)[-2:]
    coeff = operator @ pixels.reshape(len(t), -1)
    maps = coeff.reshape(2, 13, 13)
    phasor = operator @ flux
    unit = phasor[:, 0] / np.linalg.norm(phasor[:, 0])
    in_phase = (unit @ coeff).reshape(13, 13)
    lost = [
        np.tensordot(weights, pixels[i], axes=(0, 0))
        for _, i, weights in measure(o, t, flux[:, 0], np.median(np.diff(t)), primary_only=True)
    ]
    deep = np.nanmedian(lost, axis=0)
    ref = np.nanmedian(pixels, axis=0)
    summary = dict(
        sector=sector,
        x=data.x,
        y=data.y,
        n=len(t),
        frequency_day=frequency,
        sky_sin=operator[0] @ sky,
        sky_cos=operator[1] @ sky,
    )
    if motion:
        summary.update(
            sin_pct=100 * phasor[0, 0] / np.median(flux[:, 0]),
            cos_pct=100 * phasor[1, 0] / np.median(flux[:, 0]),
        )
    for i, k in enumerate(["normal", "tight", "wide"]):
        summary[k + "_pct"] = np.linalg.norm(phasor[:, i]) * 100 / np.median(flux[:, i])
    return summary, dict(deep=deep, ref=ref, sin=maps[0], cos=maps[1], inphase=in_phase)


def prepare(folder, motion=False):
    o = targets().loc[TIC]
    events = table("events", DERIVED)
    # Recompute the frequency from the compact curves, independent of results files.
    samples = []
    sectors = summaries(events, TIC).index
    with np.load(DERIVED / "curves.npz", allow_pickle=False) as data:
        for s in sectors:
            t, y = data[f"t{TIC}_s{s}"][:, :2].T
            samples.append(np.column_stack(corrected(t, 100 * (y / np.median(y) - 1), o, events)))
    times, signal = np.concatenate(samples).T
    frequency = search(times, signal, count=1)[0][0]
    items, arrays = [], {}
    for sector in sectors:
        row, images = maps(o, events, sector, frequency, motion)
        items.append(row)
        arrays.update({f"s{sector}_{key}": im for key, im in images.items()})
        print(sector, round(row["normal_pct"], 4))
    stem = "modulation-controlled" if motion else "modulation"
    write_csv(pd.DataFrame(items), folder / f"{stem}.csv")
    path = folder / f"{stem}.npz"
    if not path.exists():
        with path.open("xb") as stream:
            np.savez_compressed(stream, allow_pickle=False, **arrays)
    else:
        with np.load(path, allow_pickle=False) as z:
            for k, v in arrays.items():
                if not np.array_equal(v, z[k], equal_nan=True):
                    raise ValueError("Inconsistent archive")


def run(folder, motion=False):
    report = []
    yy, xx = np.indices((13, 13))
    stem = "modulation-controlled" if motion else "modulation"
    with np.load(DERIVED / f"{stem}.npz", allow_pickle=False) as arr:
        for m in table(stem, DERIVED).itertuples():
            amp = np.hypot(arr[f"s{m.sector}_sin"], arr[f"s{m.sector}_cos"])
            field = arr[f"s{m.sector}_inphase"]
            eclipse = arr[f"s{m.sector}_deep"]
            r = np.hypot(xx - m.x, yy - m.y)
            ap = r < 2.5
            position = centroid(field)
            target = np.array([m.x, m.y])
            corr = np.corrcoef(field[ap], eclipse[ap])[0, 1]
            sky = np.hypot(m.sky_sin, m.sky_cos)
            report.append(
                dict(
                    tic=TIC,
                    sector=m.sector,
                    normal_pct=m.normal_pct,
                    tight_pct=m.tight_pct,
                    wide_pct=m.wide_pct,
                    amplitude_peak_in=bool(ap.flat[np.nanargmax(amp)]),
                    inphase_peak_in=bool(ap.flat[np.nanargmax(field)]),
                    centre_to_target_pix=np.linalg.norm(position - target),
                    centre_to_dip_pix=np.linalg.norm(position - centroid(eclipse)),
                    profile_corr=corr,
                    peak_inner=np.max(amp[ap]),
                    peak_outer=np.nanmax(amp[r > 3.5]),
                    outside_rms=rms(field[r > 3.5]),
                    sky_per_pixel=sky,
                )
            )
    df = pd.DataFrame(report)
    print(df.round(3).to_string(index=False))
    if motion:
        # The background itself is a fitted column. Its projected coefficient is zero by design.
        df = df.drop(columns="sky_per_pixel")
    write_csv(df, folder / ("variation-controlled.csv" if motion else "variation-location.csv"))


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--prepare", action="store_true")
    p.add_argument("--motion", action="store_true")
    p.add_argument("--out", type=Path)
    args = p.parse_args()
    if args.prepare:
        prepare(args.out or DERIVED, args.motion)
    else:
        run(args.out or RESULTS, args.motion)
