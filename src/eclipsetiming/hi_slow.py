"""Use the regions outside Ca II to estimate motion on the long orbit."""

import argparse
from dataclasses import dataclass, replace
from pathlib import Path

import numpy as np
import pandas as pd

from .core import PRIMARY, RESULTS, C, table, targets, write_csv
from .hi_photosphere import (
    RESOLUTION,
    TEMP,
    Detector,
    broaden,
    detector,
    fixed_paths,
    key,
    positions,
    rvs,
    shifts,
    templates,
)
from .hi_rvs_validate import selection
from .orbit import orbit
from .spectra import CA
from .spectral_tests import blocks


@dataclass
class Tracks:
    tic: int
    data: Detector
    t: np.ndarray
    transit: np.ndarray
    fast: np.ndarray
    slow: np.ndarray
    B: float
    gamma: float
    widths: tuple[float, float]
    models: tuple[str, str]

    def times(self, keep):
        return replace(
            self,
            data=selection(self.data, keep),
            t=self.t[keep],
            transit=self.transit[keep],
            fast=self.fast[keep],
            slow=self.slow[keep],
        )

    def window(self, keep, order=4):
        d = self.data
        return replace(
            self,
            data=detector(
                d.arm, d.x[:, keep], d.depth[:, keep], d.weight[:, keep], d.scale, order, True
            ),
        )

    @property
    def wave(self):
        return np.exp(self.data.x[0] / C) * 0.1

    @property
    def regions(self):
        return np.searchsorted(CA, self.wave)

    def sampled(self, which, speed, width=None, gamma=None):
        x, bank = templates("G", self.models[which], RESOLUTION["G"])
        y = broaden(bank, self.widths[which] if width is None else width)
        zero = self.gamma if gamma is None else gamma
        return np.interp(self.data.x - zero - speed[:, None], x, y)

    def mapped(self, which, speed, width=None, gamma=None):
        if np.ptp(speed) == 0:
            return np.zeros_like(self.data.x)
        return self.data.project(self.sampled(which, speed, width, gamma))


def setup(tic, cut=380, region="metals", source="full", order=4):
    sp, _ = positions(tic)
    p = fixed_paths(tic)[0]["outer"]
    o = targets().loc[tic]
    a, b = TEMP[tic]
    d = table("hi-rvs-shapes", RESULTS)
    mask = (
        (d.tic == tic)
        & d["mask"].eq("all")
        & d.obs.eq("all")
        & d.motion
        & d.model.eq("outer")
        & ~d.separate
    )
    row = d[mask & d["first"].eq(a) & d["second"].eq(b) & d.metal.eq(0) & d.region.eq(source)]
    if len(row) != 1:
        raise ValueError("No unique shape calibration")
    par = row.iloc[0]
    data = rvs(sp, np.arange(len(sp.t)), region, True, order=order, cut=cut)
    u, v = shifts(o, sp.t, p)
    _, w = orbit(o, sp.t)
    if not np.allclose(v, p.B * w):
        raise ValueError("Changed long-period velocity")
    return Tracks(
        tic, data, sp.t, sp.transit, u, w, p.B, par.gamma, (par.width1, par.width2), (key(a), key(b))
    )


def positive(y, a, b):
    """Profile over nonnegative strengths with two columns. Include both boundaries."""
    y, a, b = [q.ravel() for q in (y, a, b)]
    aa, ab, bb = a @ a, a @ b, b @ b
    ya, yb = y @ a, y @ b
    first = max(0, ya / aa) if aa > 0 else 0.0
    last = max(0, yb / bb) if bb > 0 else 0.0
    determinant = aa * bb - ab**2
    if determinant > 1e-12 * aa * bb:
        f = (ya * bb - yb * ab) / determinant
        s = (yb * aa - ya * ab) / determinant
        if f > 0 and s > 0:
            return f, s, ya * f + yb * s
    if ya * first >= yb * last:
        return first, 0.0, ya * first
    return 0.0, last, yb * last


def grid(b, step=0.125):
    return np.unique(
        np.r_[np.arange(-12, 12 + step / 2, step), -abs(b), abs(b), -0.01, -0.001, 0.0, 0.001, 0.01]
    )


def profile(s, scales=None):
    y = s.data.project(s.data.depth)
    a = s.mapped(0, s.fast)
    _, _, null = positive(y, a, np.zeros_like(a))
    if scales is None:
        scales = grid(s.B)
    for q in scales:
        b = s.mapped(1, s.slow * q)
        f, w, g = positive(y, a, b)
        yield dict(
            B=q, predicted=(q == s.B), strength_fast=f, strength_slow=w, fast_gain=null, gain=g - null
        )


def subsets(s, extra):
    yield "all", -1, s
    if not extra:
        return
    for tag, x in (("time", blocks(s.t)), ("interval", s.regions)):
        for i in np.unique(x):
            if tag == "time":
                yield "omit_date", i, s.times(x != i)
            else:
                yield "only_wave", i, s.window(x == i, 2)
                yield "omit_wave", i, s.window(x != i)


def summary(r, s):
    best = r.loc[r.gain.idxmax()]
    fixed = r[r.predicted].iloc[0]
    flip = r[r.B.eq(-s.B)].iloc[0]
    small = r[r.B.eq(0.001 * np.sign(s.B))].iloc[0]
    return dict(
        best=best.B,
        peak=best.gain,
        at_prediction=fixed.gain,
        reverse=flip.gain,
        near_zero=small.gain,
        strength_best=best.strength_slow,
        strength_fixed=fixed.strength_slow,
    )


def run(out):
    stats = []
    curves = []
    for tic in PRIMARY:
        for cut in [380, 470, 570]:
            s = setup(tic, cut)
            for tag, i, p in subsets(s, cut == 380):
                info = dict(
                    tic=tic,
                    cut=cut,
                    case=tag,
                    index=i,
                    n=len(p.t),
                    pixels=len(p.wave),
                    low=p.wave[0],
                    high=p.wave[-1],
                    expected=p.B,
                )
                r = pd.DataFrame(profile(p))
                stats.append(dict(**info, **summary(r, p)))
                curves.append(r.assign(tic=tic, cut=cut, case=tag, index=i))
            print(tic, cut, "complete", flush=True)
    d = pd.DataFrame(stats)
    print(d.query("case=='all'").round(3).to_string(index=False))
    write_csv(pd.concat(curves, ignore_index=True), out / "hi-slow-curves.csv")
    write_csv(d, out / "hi-slow-scans.csv")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out", type=Path, default=RESULTS)
    run(p.parse_args().out)
