"""Transfer Gaia-only spectral fits to TESS medians, absolute dates and Gaia line broadening."""

import argparse
from hashlib import sha256
from pathlib import Path

import numpy as np
import pandas as pd

from .core import DAY, DERIVED, RESULTS, table, targets, write_csv
from .line_width import relation
from .orbit import orbit, rms
from .velocity_clock import score

FROZEN = {
    "gaia-profiles": "911e15a82a9812470d4bb7f4ec066312c118ca5f009f596d097ee712e2f250e4",
    "gaia-profile-visits": "506e0d61d31e4a257619e46b373151928d7dbb8f2450cd2ccc1c7883d8514c71",
}


def locked(folder):
    for name, digest in FROZEN.items():
        if sha256((folder / (name + ".csv")).read_bytes()).hexdigest() != digest:
            raise ValueError(f"Modified Gaia-only input {name}")
    return table("gaia-profiles", folder), table("gaia-profile-visits", folder)


def phase(t, p, delay):
    path = 0.0 if p.model == "no_delay" else p.A * delay / DAY
    return (t - p.origin - path) / p.period + p.phase_rad / (2 * np.pi)


def absolute(o, p, events, secondary):
    selected = events[(events.tic == p.tic) & ((events.cycle % 1 != 0) == secondary)]
    t = selected.btjd.to_numpy()
    zero = 0.0 if secondary else 0.5
    z, _ = orbit(o, t)
    turns = phase(t, p, z) - zero
    index = np.rint(turns)
    epochs = p.origin + p.period * (index + zero - p.phase_rad / (2 * np.pi))
    predicted = epochs
    if p.model != "no_delay":
        for _i in range(4):
            predicted = epochs + p.A * orbit(o, predicted)[0] / DAY
    delta = (t - predicted) * DAY
    if np.max(abs(delta)) > 0.501 * p.period * DAY:
        raise ValueError("Ambiguous eclipse index")
    return selected[["tic", "sector", "cycle", "btjd"]].assign(
        model=p.model,
        mask=p.mask,
        kind="shallow" if secondary else "deep",
        phase_error=turns - index,
        crossing=predicted,
        delta_s=delta,
        cycle_difference=index - selected.cycle.to_numpy(),
    )


def transfer(clocks):
    events = table("events", DERIVED)
    objects = targets()
    estimates = []
    visits = []
    windows = []
    for p in clocks[clocks.excluded == -1].itertuples():
        o = objects.loc[p.tic]
        for secondary in (False, True):
            info = dict(model=p.model, mask=p.mask)
            result, per_visit = score(o, events, p.A, "profile", secondary)
            epochs = absolute(o, p, events, secondary)
            med = epochs.groupby("sector").delta_s.median()
            result.update(
                **info,
                absolute_rms_s=rms(med.to_numpy()),
                absolute_min_s=med.min(),
                absolute_max_s=med.max(),
                absolute_median_s=med.median(),
                cycle_labels=epochs.cycle_difference.nunique(),
            )
            estimates.append(result)
            visits.append(per_visit.assign(**info, absolute_s=per_visit.sector.map(med)))
            windows.append(epochs)
    return pd.DataFrame(estimates), pd.concat(visits), pd.concat(windows)


def predict_width(p, t, z, v):
    u = np.sin(2 * np.pi * phase(t, p, z))
    short = p.K * u
    wide = (p.A - p.B) * v
    return {"short": short, "outer": short + wide, "opposite": short - wide}


def broadening(clocks, speeds, objects=None, params=None):
    if params is None:
        params = table("gaia-width", DERIVED)
    if objects is None:
        nss = table("nss", DERIVED)
        ids = targets().source_id
        objects = nss[nss.solution_type == "Orbital"].set_index("source_id").loc[ids]
        objects.index = ids.index
    scores = []
    details = []
    for (tic, mask, model), fits in clocks[clocks.model != "one"].groupby(["tic", "mask", "model"]):
        series = speeds[(speeds.tic == tic) & (speeds["mask"] == mask) & (speeds.model == model)]
        d = series.merge(params[params.valid], on=["tic", "transit_id"], validate="one_to_one")
        o = objects.loc[tic]
        t = d.btjd.to_numpy()
        g = d.group.to_numpy()
        if len(g) < 8 or len(np.unique(g)) < 3 or len(g) - np.bincount(g).max() < 4:
            continue
        z, v = orbit(o, t)
        expected = np.zeros_like(t)
        pred = {key: np.zeros_like(t) for key in ("short", "outer", "opposite")}
        for power in (2, 1):
            y = d.vbroad.to_numpy() ** power
            for group in np.unique(g):
                p = fits[fits.excluded == group].iloc[0]
                test = g == group
                projected = predict_width(p, t, z, v)
                if not np.allclose(
                    projected["outer"][test], (d.held1 - d.held2).to_numpy()[test], atol=1.0e-4
                ):
                    raise ValueError("Speed reconstruction failed")
                expected[test] = projected["outer"][test]
                for name, gap in projected.items():
                    x = gap**2
                    a, b = relation(y[~test], x[~test])
                    pred[name][test] = a + b * x[test]
            key = dict(tic=tic, mask=mask, model=model, power=power)
            base = (y - pred["short"]) ** 2
            for name, forecast in pred.items():
                loss = (y - forecast) ** 2
                scores.append(
                    dict(
                        **key,
                        comparison=name,
                        n=len(t),
                        rms=rms(y - forecast),
                        gain_pct=100 * (base - loss).sum() / base.sum(),
                        groups=len(np.unique(g)),
                        better=sum(np.bincount(g, weights=base - loss) > 0),
                    )
                )
            details.append(
                pd.DataFrame(
                    dict(
                        **key,
                        group=g,
                        transit_id=d.transit_id.to_numpy(),
                        btjd=t,
                        gap=expected.copy(),
                        observed=y,
                        **{k: a.copy() for k, a in pred.items()},
                    )
                )
            )
    return pd.DataFrame(scores), pd.concat(details)


def analyze(folder):
    clocks, speeds = locked(folder)
    summary, sectors, events = transfer(clocks)
    measures, widths = broadening(clocks, speeds)
    q = summary.query("model=='outer' or (model=='one' and mask=='all')")
    print(
        q[
            [
                "tic",
                "mask",
                "kind",
                "model",
                "scale",
                "linear_rms_s",
                "gaia_rms_s",
                "improved",
                "absolute_rms_s",
                "absolute_min_s",
                "absolute_max_s",
                "cycle_labels",
            ]
        ]
        .round(3)
        .to_string(index=False)
    )
    print(measures.query("model=='outer' and power==2").round(2).to_string(index=False))
    for data, name in [
        (summary, "profile-timing"),
        (sectors, "profile-sectors"),
        (events, "profile-crossings"),
        (measures, "profile-broadening"),
        (widths, "profile-width-predictions"),
    ]:
        write_csv(data, folder / f"{name}.csv")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=RESULTS)
    analyze(parser.parse_args().out)
