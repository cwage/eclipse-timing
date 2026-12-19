"""Predict the observed RAVE fluxes outside calcium from Gaia-calibrated line shapes."""

import argparse
from dataclasses import dataclass, replace
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.optimize import nnls

from .core import DERIVED, RESULTS, C, table, write_csv
from .hi_kovalev import locked
from .hi_photosphere import broaden, key, templates
from .hi_rave_plan import paths
from .hi_slow_iron import REST
from .spectra import CA


def vacuum(air):
    # Invert Morton (1991), as used by SDSS. Both inputs and output in Angstroms.
    v = air
    for _ in range(4):
        v = air * (1.0 + 2.735182e-4 + 131.4182 / v**2 + 2.76249e8 / v**4)
    return v


@dataclass
class Observation:
    wave: np.ndarray
    flux: np.ndarray
    error: np.ndarray
    q: np.ndarray

    def project(self, y):
        z = y / self.error
        return z - (z @ self.q) @ self.q.T

    @property
    def y(self):
        return self.project(1 - self.flux)

    @property
    def x(self):
        return C * np.log(self.wave)


def read(section="metals", cut=380, order=4):
    d = table("rave-flux", DERIVED)
    v = vacuum(d.angstrom.to_numpy())
    speed = C * (v[:, None] / (10 * CA) - 1.0)
    far = abs(speed).min(axis=1) > cut
    center = (v >= 8465) & (v <= 8695)
    all_wave = (v >= 8420) & (v <= 8775)
    iron = abs(C * np.log(v / (10 * REST))) <= 110
    if section == "paschen":
        use = (v > 8736) & (v < 8774)
        order = 2
    elif section == "oxygen":
        use = (v > 8434) & (v < 8462)
        order = 2
    elif section.startswith("ca"):
        use = abs(speed[:, int(section[-1]) - 1]) < 225
        order = 1
    elif section == "iron":
        use = iron
        order = 1
    else:
        use = {
            "metals": center & far,
            "full": center,
            "extended": all_wave & far,
            "extra": all_wave & ~center & far,
            "extra_blue": all_wave & (v < 8465),
            "extra_red": all_wave & (v > 8695),
            "extra_weak": all_wave & ~center & (np.abs(v - 8449) > 9.0) & (np.abs(v - 8753) > 16.0),
            "no_iron": center & far & ~iron,
            "low": center & far & (v < 8580),
            "high": center & far & (v >= 8580),
        }[section]
    a = v[use]
    err = d.err.to_numpy()[use]
    if np.any(err <= 0) or len(a) < order + 4:
        raise ValueError("Insufficient RAVE coverage")
    basis = np.polynomial.legendre.legvander(2 * (a - a.mean()) / np.ptp(a), order)
    q = np.linalg.qr(basis / err[:, None])[0]
    return Observation(a, d.flux.to_numpy()[use], err, q)


@dataclass
class Physical:
    label: str
    stars: tuple
    width: tuple
    shift: np.ndarray
    scale: np.ndarray
    resolution: float = 7500.0

    def columns(self, d, delta=0.0):
        v = d.x
        vals = []
        for k, w, q in zip(self.stars, self.width, self.shift, strict=True):
            x, b = templates("G", k, self.resolution)
            s = broaden(b, w)
            if v.min() - np.max(q) - delta < x[0] or v.max() - np.min(q) - delta > x[-1]:
                raise ValueError("RAVE wavelength out of model range")
            raw = np.interp(v[None, :] - q[:, None] - delta, x, s)
            line = np.trapezoid(raw, axis=0) / (len(q) - 1) if len(q) > 1 else raw[0]
            vals.append(d.project(line))
        return np.array(vals)


def predicted(shapes=None):
    d = locked()
    if shapes is None:
        shapes = {(m, i): v for m, i, v in paths()}
    for section in ["calcium", "full", "metals"]:
        p = d[(d.section == section) & (d.omitted == -1)]
        for r in p.itertuples():
            v = shapes[r.model, -1]
            f = np.array([r.relative1, 1 - r.relative1])[: len(v)]
            label = r.model if section == "calcium" else f"{r.model}_{section}"
            yield Physical(
                label,
                (key(6000),) * len(v),
                (r.width1, r.width2)[: len(v)],
                v + r.fast - np.trapezoid(v[0]) / (len(v[0]) - 1) - r.offset,
                f,
            )


def trials(models):
    one = models["one"]
    pair = models["outer"]
    for label in ["one", "outer", "tess", "one_metals", "outer_metals", "one_full", "outer_full"]:
        yield models[label]
    # The table velocities are in the wavelength frame of the archived spectrum.
    r = table("hi-kovalev", DERIVED).iloc[0]
    drift = pair.shift - pair.shift.mean(axis=1)[:, None]
    yield replace(one, label="pub_one", stars=(key(6600),), width=(r.width0,), shift=np.array([[r.rv0]]))
    q = replace(pair, label="pub_speeds", shift=drift + np.array([[r.rv1], [r.rv2]]))
    yield q
    yield replace(q, label="pub_widths", width=(r.width1, r.width2), shift=np.array([[r.rv1], [r.rv2]]))
    yield replace(
        q,
        label="pub_atmospheres",
        width=(r.width1, r.width2),
        shift=np.array([[r.rv1], [r.rv2]]),
        stars=(key(7000), key(6400)),
        scale=np.array([0.5, 0.5]),
    )
    yield replace(
        pair,
        label="pub_gap",
        shift=pair.shift + np.array([[0.0], [r.rv2 - r.rv1 + np.mean(pair.shift[0] - pair.shift[1])]]),
    )
    yield replace(
        pair,
        label="same",
        shift=pair.shift + np.array([[0.0], [np.mean(pair.shift[0] - pair.shift[1])]]),
    )
    yield replace(pair, label="reverse", shift=pair.shift[::-1])
    for model in [one, pair]:
        for res in [6500, 8500]:
            yield replace(model, label=model.label + str(res), resolution=res)


def score(d, p, delta=0.0):
    cols = p.columns(d, delta)
    y = d.y
    x = p.scale @ cols
    amp = max(y @ x, 0.0) / (x @ x)
    dy = y - amp * x
    a, rss = nnls(cols.T, y)
    return dict(
        label=p.label,
        n=len(y),
        delta=delta,
        norm=y @ y,
        amp=amp,
        rss=dy @ dy,
        gain=amp * amp * (x @ x),
        corr=(y @ x) / np.sqrt(y @ y * (x @ x)),
        free_rss=rss**2,
        free_gain=y @ y - rss**2,
        free_fraction=a[0] / a.sum() if a.sum() > 0 else np.nan,
    )


def regions():
    for region in [
        "metals",
        "extra",
        "extended",
        "low",
        "high",
        "no_iron",
        "iron",
        "ca1",
        "ca2",
        "ca3",
        "full",
    ]:
        yield region, 380, 4
    for cut in [470, 570]:
        yield "metals", cut, 4
    for order in [2, 7, 12, 22]:
        yield "metals", 380, order


def run(out):
    rows = []
    models = {m.label: m for m in predicted()}
    for section, cut, order in regions():
        d = read(section, cut, order)
        for p in trials(models):
            rec = score(d, p)
            rows.append(dict(region=section, cut=cut, order=d.q.shape[1] - 1, **rec))
    result = pd.DataFrame(rows)
    print(result.query("region=='metals' and order==4 and cut==380").round(3).to_string(index=False))
    write_csv(result, out / "hi-rave-fit.csv")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out", type=Path, default=RESULTS)
    run(p.parse_args().out)
