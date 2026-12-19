"""Time the same archived brightness measurements with the individual-event estimator."""

import argparse
from pathlib import Path

import numpy as np
import pandas as pd

from .core import BJD0, DERIVED, RESULTS, table, write_csv
from .orbit import design, orbit, rms, solve
from .roberts import LATE, TIC, light_curves
from .tess import measure
from .timing import validate
from .velocity_clock import score, stars


def forecast_values():
    o = stars().loc[TIC]
    frame = table("crosscheck-sectors", RESULTS)
    fc = frame[(frame["sample"] == "all") & (frame.source == "late_only")]
    coeff = table("velocity-coefficients", RESULTS)
    a = coeff.loc[(coeff.tic == TIC) & (coeff.estimator == "pipeline") & ~coeff.harmonic, "scale"].item()
    effects = {}
    for kind in ("deep", "shallow"):
        early = fc[(fc.kind == kind) & (fc.sector < 100)]
        late = fc[(fc.kind == kind) & (fc.sector >= 100)]
        x = design(o, early.cycle)
        y = early.offset.to_numpy()
        beta = solve(x[:, :2], y - a * x[:, 2])
        prediction = design(o, late.cycle) @ np.r_[beta, a]
        if not np.allclose(
            late.offset.to_numpy() - prediction, late.gaia_error_s.to_numpy(), atol=1.0e-5
        ):
            raise ValueError("Forecast differs from season omission test")
        effects[kind] = beta
    return o, a, effects


def event_times(o, mode):
    seen = []
    for s, (t, flux) in light_curves(mode).items():
        dt = np.median(np.diff(t))
        for obs, _, _ in measure(o, t - BJD0, flux, dt):
            seen.append(dict(tic=TIC, mode=mode, sector=s, **obs))
    return pd.DataFrame(seen)


def match(frames):
    keys = ["sector", "cycle"]
    if any(d.duplicated(keys).any() for d in frames):
        raise ValueError("Duplicate events")
    ids = frames[0][keys]
    for frame in frames[1:]:
        ids = ids.merge(frame[keys], on=keys, validate="one_to_one")
    return [d.merge(ids, on=keys, validate="one_to_one") for d in frames]


def pooled(o, scale, frame):
    """Score existing pooled shifts on the same season metric. The templates use all sectors."""
    t = frame.btjd.to_numpy()
    delay = orbit(o, t)[0]
    y = frame.offset_s.to_numpy()
    seasons = np.cumsum(np.diff(t, prepend=t[0]) > 85)
    x = np.column_stack([np.ones(len(t)), (t - t.mean()) / 365.25, delay])
    constant = validate(x[:, :2], y, seasons)
    fixed = validate(x[:, :2], y - scale * delay, seasons)
    fitted = validate(x, y, seasons)
    return dict(
        tic=TIC,
        source=frame["mode"].iloc[0],
        kind="pooled",
        sectors=len(t),
        seasons=len(np.unique(seasons)),
        scale=scale,
        free_scale=solve(x, y)[-1],
        linear_rms_s=rms(constant),
        gaia_rms_s=rms(fixed),
        fit_rms_s=rms(fitted),
        improved=sum(abs(fixed) < abs(constant)),
        improved_seasons=sum(
            rms(fixed[seasons == k]) < rms(constant[seasons == k]) for k in np.unique(seasons)
        ),
    )


def analyze(folder):
    o = stars().loc[TIC]
    v = table("velocity-coefficients", folder)
    scale = v.loc[(v.tic == TIC) & (v.estimator == "pipeline") & ~v.harmonic, "scale"].item()
    modes = ["native", "late_only", "retimed", "retimed_det"]
    frames = [event_times(o, mode) for mode in modes]
    common = match(frames)
    pixels = table("cohort-events", DERIVED).query("tic==@TIC").assign(mode="pixels")
    paired = match([*frames, pixels])
    results = []
    details = []
    for sample, series in [("all", [*frames, pixels]), ("curves", common), ("shared", paired)]:
        for frame in series:
            source = frame["mode"].iloc[0]
            for secondary in (False, True):
                row, detail = score(o, frame, scale, source, secondary)
                if detail is None:
                    raise ValueError("Insufficient sectors")
                results.append(dict(sample=sample, **row))
                details.append(detail.assign(sample=sample))
    # The first three datasets differ by timestamps only.
    for a, b in zip(common[:2], common[1:3], strict=True):
        if not np.array_equal(a.cycle, b.cycle) or not np.array_equal(a.sector, b.sector):
            raise ValueError("Unmatched event IDs")
    a, b = common[:2]
    if not np.array_equal(a[~a.sector.isin(LATE)].offset_s, b[~b.sector.isin(LATE)].offset_s):
        raise ValueError("An earlier event moved on the nominal clock")
    for _mode, frame in table("roberts-points", folder).groupby("mode"):
        results.append(dict(sample="sectors", **pooled(o, scale, frame)))
    data = pd.DataFrame(results)
    print(
        data.loc[
            data["sample"] != "curves",
            [
                "sample",
                "source",
                "kind",
                "events",
                "boundary",
                "free_scale",
                "linear_rms_s",
                "gaia_rms_s",
                "fit_rms_s",
                "improved",
            ],
        ]
        .round(2)
        .to_string(index=False)
    )
    write_csv(data, folder / "crosscheck.csv")
    write_csv(pd.concat(details, ignore_index=True), folder / "crosscheck-sectors.csv")
    write_csv(
        pd.concat([*frames, pixels], ignore_index=True),
        folder / "crosscheck-events.csv",
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=RESULTS)
    analyze(parser.parse_args().out)
