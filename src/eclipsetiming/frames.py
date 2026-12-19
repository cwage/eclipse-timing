"""Retain one calibrated, sky-subtracted 13 × 13 TESS exposure for every later data point."""

import argparse
from pathlib import Path

import numpy as np
from astropy.io import fits

from .core import DAY, DERIVED, PRIMARY, RESULTS, cutout, table, targets
from .early import HALF, TEST
from .tess import extract

ARCHIVE = "early-frames.npz"


def key(tic, sector):
    return f"t{tic}_s{sector}"


def selected(field):
    data = table("early-" + field, RESULTS)
    return data[(data.source == "aperture") & (data["shape"] == "trapezoid")]


def samples(t, clock, events):
    """Reconstruct the common observed windows using the saved approximate folding clock."""
    phase = (t - clock.epoch) / clock.period
    used = np.zeros(len(t), bool)
    for r in events[events.model == "constant"].sort_values("cycle").itertuples():
        lo, hi = np.searchsorted(phase, [r.cycle - HALF, r.cycle + HALF])
        if hi - lo != r.n or used[lo:hi].any():
            raise ValueError(f"Window membership differs for {r.tic} sector {r.sector}, cycle {r.cycle}")
        used[lo:hi] = True
        yield r, np.arange(lo, hi)


def validate(frames, mask, expected):
    if frames.shape != (len(expected), 13, 13) or mask.shape != (13, 13):
        raise ValueError("Unexpected cutout dimensions")
    if not mask.any() or not np.isfinite(frames[:, mask]).all():
        raise ValueError("Missing aperture pixel")
    flux = frames[:, mask].astype(float).sum(axis=1)
    rel = np.abs(flux / expected - 1) * 1e6
    if np.max(rel) > 0.1:
        raise ValueError("Aperture sum disagrees by more than 0.1 ppm")
    return rel


def prepare(folder):
    clocks = selected("clocks")
    events = selected("events")
    payload = {}
    with np.load(DERIVED / "curves.npz", allow_pickle=False) as series:
        for tic in PRIMARY:
            o = targets().loc[tic]
            clock = clocks[(clocks.tic == tic) & (clocks.model == "constant")].iloc[0]
            for sector in TEST[tic]:
                p = cutout(tic, sector)
                if fits.getheader(p, 2)["NAXIS1"] != 13 or fits.getheader(p, 2)["NAXIS2"] != 13:
                    raise ValueError("Expected a 13 by 13 stamp")
                _, d = extract(tic, sector, o)
                if d is None:
                    raise ValueError("Target missing")
                prefix = key(tic, sector)
                t, f = series[prefix][:, :2].T
                accepted = np.flatnonzero(d.use[:, 0])
                if not np.array_equal(d.t[accepted], t) or not np.array_equal(d.flux[accepted, 0], f):
                    raise ValueError("Exposure sequence differs from the original reduction")
                subset = events[(events.tic == tic) & (events.sector == sector)]
                i = np.concatenate([j for _, j in samples(t, clock, subset)])
                frames = d.pixels[accepted[i]].astype("<f4")
                ppm = validate(frames, d.aperture, f[i])
                print(tic, sector, len(i), "maximum difference", round(ppm.max(), 5), "ppm", flush=True)
                payload[prefix] = frames
                payload[prefix + "_mask"] = d.aperture
                payload[prefix + "_index"] = i
                payload[prefix + "_xy"] = np.array([d.x, d.y])
                del d
    path = folder / ARCHIVE
    path.parent.mkdir(parents=True, exist_ok=True)
    if path.exists():
        with np.load(path, allow_pickle=False) as existing:
            if set(existing.files) != set(payload) or any(
                not np.array_equal(existing[k], v, equal_nan=True) for k, v in payload.items()
            ):
                raise ValueError("The saved frames changed")
    else:
        with path.open("xb") as output:
            np.savez_compressed(output, allow_pickle=False, **payload)


def stream(archive=DERIVED):
    """Iterate over all visits in the presentation order, checking the displayed points."""
    clocks = selected("clocks")
    events = selected("events")
    with (
        np.load(archive / ARCHIVE, allow_pickle=False) as images,
        np.load(DERIVED / "curves.npz", allow_pickle=False) as series,
    ):
        for tic in PRIMARY:
            clock = clocks[(clocks.tic == tic) & (clocks.model == "constant")].iloc[0]
            for sector in TEST[tic]:
                prefix = key(tic, sector)
                subset = events[(events.tic == tic) & (events.sector == sector)]
                t, f = series[prefix][:, :2].T
                windows = list(samples(t, clock, subset))
                i = np.concatenate([j for _, j in windows])
                if not np.array_equal(i, images[prefix + "_index"]):
                    raise ValueError("Unexpected mapping between points and images")
                frames = images[prefix]
                mask = images[prefix + "_mask"]
                ppm = validate(frames, mask, f[i])
                positions = images[prefix + "_xy"]
                first = 0
                for r, ind in windows:
                    k = first + len(ind)
                    group = subset[subset.cycle == r.cycle].set_index("model", verify_integrity=True)
                    zero = clock.epoch + r.cycle * clock.period + r.forecast_s / DAY
                    offsets = group.forecast_s - r.forecast_s
                    if not np.allclose(group.predicted_btjd, zero + offsets / DAY, atol=2e-8, rtol=0):
                        raise ValueError("Forecast times changed")
                    # Recover the absolute reference time from the exact exposure vector and
                    # the validated reference clock, to the precision of the archived CSV.
                    yield (
                        r,
                        dict(
                            t=t[ind],
                            f=f[ind],
                            median=np.median(f),
                            zero=zero,
                            shifts=offsets,
                            images=frames[first:k],
                            mask=mask,
                            xy=positions,
                            max_ppm=ppm[first:k].max(),
                            best_s=r.error_s,
                        ),
                    )
                    first = k


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=DERIVED)
    prepare(parser.parse_args().out)
