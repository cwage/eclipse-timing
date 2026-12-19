"""Match the original fields to Kovalev (2026), Table 2, including unselected spectra."""

import argparse
import hashlib
import io

import numpy as np
import pandas as pd
from astropy.coordinates import SkyCoord

from .core import DERIVED, RESULTS, table, targets, write_csv
from .fetch import get, save
from .hi_other import OLDER
from .rave import OBSERVATION

URL = "https://content.cld.iop.org/journals/0067-0049/287/2/72/revision1/apjsaebf86t2_mrt.txt"
PATH = OLDER / "apjsaebf86t2_mrt.txt"
DIGEST = "ac0f59f47889676b6957e731ae1d8d573456c80849529c62f072d04a965bf434"


def locked(folder=RESULTS):
    path = folder / "hi-rave-forecast.csv"
    if hashlib.sha256(path.read_bytes()).hexdigest() != DIGEST:
        raise ValueError("RAVE predictions changed")
    return table("hi-rave-forecast", folder)


def validate(blob):
    head = blob[:6000]
    if not all(x in head for x in (b"Kovalev", b"Table: Catalog for RAVE DR6", b"372-375", b"SB2")):
        raise ValueError("Unexpected RAVE catalogue")
    if len(blob) != 195403840 or blob.count(OBSERVATION.encode()) != 1:
        raise ValueError("Missing rows in RAVE catalogue")


def fetch():
    if not PATH.exists():
        b = get(URL)
        validate(b)
        save(PATH, b)
    else:
        validate(PATH.read_bytes())


def decode(row):
    return dict(
        ra=float(row[:9]),
        dec=float(row[10:19]),
        repeats=int(row[20:31]),
        id_rave=row[32:48].strip(),
        hrv=float(row[49:57]),
        snr=float(row[58:63]),
        flags=row[64:69].strip(),
        obs_id=row[70:91].strip(),
        rv0=float(row[112:119]),
        e0=float(row[120:126]),
        rv1=float(row[127:134]),
        e1=float(row[135:141]),
        rv2=float(row[142:149]),
        e2=float(row[150:156]),
        temp1=float(row[157:162]),
        logg1=float(row[163:167]),
        metal=float(row[168:173]),
        width1=float(row[174:180]),
        temp2=float(row[203:208]),
        logg2=float(row[209:213]),
        width2=float(row[214:220]),
        temp0=float(row[238:243]),
        width0=float(row[255:261]),
        chi_single=float(row[284:303]),
        chi_pair=float(row[304:323]),
        fimp=float(row[324:331]),
        fraction=float(row[347:353]),
        mjd=float(row[361:370]),
        sb2=row[371:375].strip(),
    )


def extract():
    blob = PATH.read_bytes()
    validate(blob)
    with io.BytesIO(blob) as f:
        while b"372-375" not in next(f):
            pass
        next(f)
        lines = f.readlines()
    if len(lines) != 518302:
        raise ValueError(f"Wrong RAVE row count {len(lines)}")
    x = np.array([float(r[:9].strip() or b"nan") for r in lines])
    y = np.array([float(r[10:19].strip() or b"nan") for r in lines])
    rows = []
    for tic, o in targets().iterrows():
        mask = np.flatnonzero((abs(x - o.ra) < 0.15) & (abs(y - o.dec) < 0.02))
        sep = SkyCoord(x[mask], y[mask], unit="deg").separation(SkyCoord(o.ra, o.dec, unit="deg")).arcsec
        for j in np.flatnonzero(sep < 60):
            r = decode(lines[mask[j]].decode())
            rows.append(dict(tic=tic, sep_as=sep[j], **r))
    d = pd.DataFrame(rows)
    if (d.obs_id == OBSERVATION).sum() != 1:
        raise ValueError("Wrong RAVE observation")
    print(d.round(3).to_string(index=False))
    write_csv(d, DERIVED / "hi-kovalev.csv")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--fetch", action="store_true")
    if p.parse_args().fetch:
        fetch()
    else:
        extract()
