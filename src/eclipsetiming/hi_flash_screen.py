"""Apply the same roughly half-hour rapid-change screen to K2 and TESS."""

import argparse
from pathlib import Path

import numpy as np
import pandas as pd

from .core import DAY, DERIVED, RESULTS, table, targets, write_csv
from .hi_fetch import TIC
from .hi_k2 import CADENCE, read
from .hi_tess import SECTORS


def light_curves():
    data = read()
    yield "K2", data["t"], data["flux"], data["bkg"].astype(float), CADENCE
    with np.load(DERIVED / "curves.npz", allow_pickle=False) as z:
        for k in SECTORS:
            t, y, b = z[f"t{TIC}_s{k}"][:, :3].T
            yield f"S{k}", t, y, b, np.median(np.diff(t))


def points(o, name, t, counts, bkg, dt):
    """The signal is the deviation from the previous two bin means extrapolated linearly."""
    q = (t - o.epoch_btjd) / o.inner_days
    good = abs(q - 0.5 * np.rint(q * 2)) > 0.065
    n = round(1800 / (dt * DAY))
    norm = 100 * (counts / np.median(counts) - 1)
    candidates = np.arange(2 * n, len(t) - 2 * n + 1)
    index = candidates[:, None] + np.arange(-2 * n, 2 * n)
    keep = good[index].all(axis=1) & (np.max(np.diff(t[index], axis=1), axis=1) < 1.2 * dt)
    pick = index[keep].reshape(-1, 4, n)
    u, v, w, x = norm[pick].mean(axis=2).T
    a, b, c, d = t[pick].mean(axis=2).T
    slope = (v - u) / (b - a)
    first = w - v - slope * (c - b)
    second = x - v - slope * (d - b)
    pos = (first >= 1) & (second >= 0.5)
    neg = (first <= -1) & (second <= -0.5)
    m = candidates[keep]
    matched = dict()
    for label, y in [("before", -o.inner_days), ("after", o.inner_days)]:
        when = c + y
        j = np.searchsorted(t, when)
        ok = (j > 0) & (j < len(t))
        i = j[ok]
        short = (t[i] - t[i - 1]) <= 2.5 * dt
        pred = np.interp(when, t, norm)
        pred[~ok] = np.nan
        pred[np.flatnonzero(ok)[~short]] = np.nan
        matched[label] = pred
    return pd.DataFrame(
        dict(
            visit=name,
            index=m,
            btjd=c,
            cadences=n,
            phase=((c - o.epoch_btjd) / o.inner_days) % 1,
            first_pct=first,
            second_pct=second,
            bright=pos,
            dark=neg,
            previous_pct=v,
            level_pct=w,
            mean_after_pct=x,
            background_change=bkg[pick[:, 2]].mean(1) - bkg[pick[:, 1]].mean(1),
            **matched,
        )
    )


def select(d):
    """Keep the largest change of each sign in windows that overlap or nearly touch."""
    out = []
    counts = []
    for name, g in d.groupby("visit", sort=False):
        summary = dict(
            visit=name,
            steps=len(g),
            cadences=g.cadences.iloc[0],
            spread_pct=1.4826 * np.median(abs(g.first_pct - g.first_pct.median())),
        )
        for key, sgn in [("bright", 1), ("dark", -1)]:
            subset = g[g[key]].copy()
            top = g.loc[(sgn * g.first_pct).idxmax()]
            summary[key + "_max"] = top.first_pct
            summary[key + "_btjd"] = top.btjd
            summary[key + "_following"] = top.second_pct
            summary[key + "_hits"] = len(subset)
            groups = (subset.btjd.diff().fillna(0) > 2 / 24).cumsum()
            summary[key + "_events"] = groups.nunique()
            for _, h in subset.groupby(groups):
                r = h.loc[(sgn * h.first_pct).idxmax()]
                out.append(dict(**r.to_dict(), sign=sgn, hits=len(h)))
        counts.append(summary)
    return pd.DataFrame(counts), pd.DataFrame(out)


def run(folder):
    o = targets().loc[TIC]
    d = pd.concat([points(o, m, t, y, b, h) for m, t, y, b, h in light_curves()], ignore_index=True)
    state, event = select(d)
    times = table("hi-flash-clock", RESULTS)
    if not np.array_equal(times.cadence.to_numpy(), read()["cadenceno"]):
        raise ValueError("Changed K2 cadence order")
    print(state.round(3).to_string(index=False))
    print(
        event.nlargest(6, "first_pct")[
            ["visit", "btjd", "phase", "first_pct", "second_pct", "level_pct", "before", "after"]
        ]
        .round(4)
        .to_string(index=False)
    )
    for kind, df in [("search", state), ("candidates", event), ("trials", d)]:
        write_csv(df, folder / ("hi-flash-" + kind + ".csv"))


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out", type=Path, default=RESULTS)
    run(p.parse_args().out)
