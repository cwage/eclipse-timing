"""Check a 2017 heliocentric velocity and locate the calcium lines in its spectrum."""

import argparse
import gzip
import io

import numpy as np
import pandas as pd
from astropy.coordinates import SkyCoord, get_body_barycentric_posvel
from astropy.io import fits
from astropy.time import Time
from scipy.optimize import least_squares

from .core import BJD0, DAY, DERIVED, RESULTS, C, table, targets, write_csv
from .fetch import get, save
from .hi_fetch import SOURCE, TIC
from .hi_history import models, parameters
from .hi_k2 import EPIC
from .hi_other import CATALOGUES, OLDER, parse
from .orbit import orbit, solve
from .spectra import CA

ID = 618308086
FILE = OLDER / f"{ID}.fits.gz"
URL = f"https://www.lamost.org/dr7/v2.0/spectrum/fits/{ID}"


def validate(raw):
    h = fits.Header.fromfile(io.BytesIO(gzip.decompress(raw)))
    if h["OBSID"] != ID or (h["NAXIS1"], h["NAXIS2"]) != (3904, 5):
        raise ValueError("Unexpected LAMOST release or geometry")
    if not (h["VACUUM"] and h["HELIO"] and h["OFFSET"] and h["NEXP"] == 3):
        raise ValueError("Unexpected wavelength or position convention")
    return h


def fetch():
    if not FILE.exists():
        data = get(URL)
        validate(data)
        save(FILE, data)


def inputs():
    records = {}
    overview = []
    for name, source in CATALOGUES.items():
        rows = parse((OLDER / (name + ".tsv")).read_bytes(), source)
        overview.append(dict(survey=name, catalogue=source, radius_arcseconds=10, n=len(rows)))
        if name in ("lamost-low", "lamost-afgk"):
            if len(rows) != 1 or rows[0]["GaiaDR2"] != SOURCE or int(rows[0]["ObsID"]) != ID:
                raise ValueError("Cross-match changed")
            records[name] = rows[0]
    a = records["lamost-low"]
    b = records["lamost-afgk"]
    if not a["tcomment"].endswith(str(EPIC)) or a["FiberMask"] != "64":
        raise ValueError("Unexpected EPIC or LAMOST flag")
    write_csv(pd.DataFrame(overview), DERIVED / "hi-other.csv")
    h = validate(FILE.read_bytes())
    o = targets().loc[TIC]
    star = SkyCoord(o.ra, o.dec, unit="deg")
    name = SkyCoord(h["RA"], h["DEC"], unit="deg")
    fiber = SkyCoord(h["RA_OBS"], h["DEC_OBS"], unit="deg")
    if (
        star.separation(name).arcsec > 1
        or abs(name.separation(fiber).arcsec - h["OFFSET_V"]) > 0.02
        or abs(float(b["RV"]) - C * h["Z"]) > 0.01
        or h["FIBERMAS"] != int(a["FiberMask"])
    ):
        raise ValueError("LAMOST position or reported velocity mismatch")
    with fits.open(FILE) as hd:
        f, w, x, mask1, mask2 = hd[0].data.astype(float)
    if not np.allclose(x, 10 ** (h["COEFF0"] + np.arange(len(x)) * h["COEFF1"]), rtol=4e-7):
        raise ValueError("Different wavelength assignment")
    write_csv(
        pd.DataFrame(
            dict(vacuum_nm=x / 10, flux=f, ivar=w, and_mask=mask1.astype(int), or_mask=mask2.astype(int))
        ),
        DERIVED / "hi-lamost-spectrum.csv",
    )
    row = dict(
        obsid=ID,
        epic=EPIC,
        source_id=SOURCE,
        date_utc=h["DATE-OBS"],
        n=h["NEXP"],
        seconds=h["EXPTIME"],
        mask=h["FIBERMAS"],
        offset_as=h["OFFSET_V"],
        ra=h["RA"],
        dec=h["DEC"],
        target_separation_as=name.separation(star).arcsec,
        fibre_separation_as=fiber.separation(star).arcsec,
        rv=float(b["RV"]),
        rv_error=float(b["e_RV"]),
        header_z=h["Z"],
        header_z_err=h["Z_ERR"],
        redshift=float(a["z"]),
        e_redshift=float(a["e_z"]),
        subclass=h["SUBCLASS"],
        pipeline=h["VERSPIPE"],
    )
    write_csv(pd.DataFrame([row]), DERIVED / "hi-lamost.csv")


def epoch(o, utc):
    tm = Time(utc, scale="utc")
    star = SkyCoord(o.ra, o.dec, unit="deg")
    _, vel = get_body_barycentric_posvel("sun", tm)
    earth, _ = get_body_barycentric_posvel("earth", tm)
    direction = star.cartesian.xyz.value
    correction = earth.xyz.to_value("km") @ direction / (C * DAY)
    # Positive motion of the Sun toward the target increases the inferred
    # barycentric radial velocity compared with the heliocentric velocity.
    return tm.tdb.jd - BJD0 + correction, vel.xyz.to_value("km/s") @ direction


def compare(o, obs):
    btjd, sun = epoch(o, obs.date_utc)
    rv = obs.rv + sun
    clocks = models(o)
    velocities, _ = parameters(o, clocks)
    sample = btjd + np.linspace(-0.5, 0.5, 41) * obs.seconds / DAY
    _, v = orbit(o, sample)
    rows = []
    for rec in velocities.itertuples():
        c = clocks[rec.model]
        phase = c.advance(o, sample) % 1
        y = rec.gaia_gamma - rec.gaia_amplitude * np.sin(2 * np.pi * phase) + c.k * v
        rows.append(
            dict(
                model=rec.model,
                btjd=btjd,
                phase=phase[20],
                predicted_kms=y[20],
                range_kms=np.ptp(y),
                average_kms=np.mean(y),
                heliocentric_kms=obs.rv,
                solar_kms=sun,
                barycentric_kms=rv,
                pipeline_error_kms=obs.rv_error,
                residual_kms=rv - y[20],
                gaia_fit_rms_kms=rec.gaia_rms,
            )
        )
    return pd.DataFrame(rows)


def line_fit(spectrum, which, window, degree, weighted, restrict=False):
    chunks = []
    for j in which:
        v = C * (spectrum.vacuum_nm.to_numpy() / CA[j] - 1)
        use = (
            (abs(v) <= window) & (spectrum.ivar > 0) & (spectrum.and_mask == 0) & (spectrum.or_mask == 0)
        )
        part = spectrum[use]
        if len(part) < 8:
            raise ValueError("Not enough unflagged wavelengths")
        y = part.flux.to_numpy()
        norm = np.median(y)
        w = norm * np.sqrt(part.ivar.to_numpy()) if weighted else np.ones(len(y))
        s = v[use]
        x = np.polynomial.polynomial.polyvander(s / window, degree)
        chunks.append((s, x, y / norm, w))

    def residual(z):
        centre, sigma = z
        result = []
        for s, x, y, w in chunks:
            feature = np.exp(-0.5 * ((s - centre) / sigma) ** 2)
            mat = np.column_stack([x, -feature])
            coeff = solve(mat * w[:, None], y * w)
            if restrict and coeff[-1] < 0:
                coeff = np.r_[solve(x * w[:, None], y * w), 0.0]
            result.extend((y - mat @ coeff) * w)
        return np.array(result)

    opts = [
        least_squares(residual, [centre, 100.0], bounds=([-250.0, 40.0], [250.0, 260.0]))
        for centre in (-140.0, 0.0, 140.0)
    ]
    opt = min(opts, key=lambda z: z.cost)
    if not opt.success:
        raise ValueError("No calcium solution")
    return dict(
        lines="+".join(str(j + 1) for j in which),
        window_kms=window,
        degree=degree,
        weighted=weighted,
        n=len(opt.fun),
        centre_kms=opt.x[0],
        sigma_kms=opt.x[1],
        boundary=bool(np.any(opt.active_mask)),
    )


def run():
    o = targets().loc[TIC]
    obs = table("hi-lamost", DERIVED).iloc[0]
    pred = compare(o, obs)
    write_csv(pred, RESULTS / "hi-lamost-test.csv")
    spec = table("hi-lamost-spectrum", DERIVED)
    for restrict, key in [(False, "lines"), (True, "absorption")]:
        lines = pd.DataFrame(
            [
                line_fit(spec, seq, window, degree, weighted, restrict)
                for seq in [(0,), (1,), (2,), (0, 1, 2), (1, 2)]
                for window in [410, 540, 690]
                for degree in [1, 2]
                for weighted in [True, False]
            ]
        )
        write_csv(lines, RESULTS / f"hi-lamost-{key}.csv")
    print(pred.iloc[:6].round(4).to_string(index=False))
    print(lines.groupby("lines").centre_kms.agg(["min", "median", "max"]).round(3))
    print(lines[lines.boundary].groupby("lines").size())


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--fetch", action="store_true")
    p.add_argument("--prepare", action="store_true")
    args = p.parse_args()
    if args.fetch:
        fetch()
    elif args.prepare:
        inputs()
    else:
        run()
