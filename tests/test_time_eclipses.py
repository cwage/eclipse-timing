"""The README example and a light curve independent of the archived stars."""

import csv
import sys

import numpy as np
import pandas as pd
import pytest

from eclipsetiming.core import DERIVED
from tools.time_eclipses import main, timings


def test_readme_example(monkeypatch, capsys):
    args = ["--period-days", "0.7985752", "--epoch", "2460937.0814024", "--width-min", "68"]
    monkeypatch.setattr(sys, "argv", ["time_eclipses.py", str(DERIVED / "original-light.csv"), *args])
    main()
    rows = list(csv.DictReader(capsys.readouterr().out.splitlines()))
    assert [r["cycle"] for r in rows] == ["0", "1"]
    assert [r["offset_s"] for r in rows] == ["-54.2", "16.1"]
    assert [r["depth_pct"] for r in rows] == ["3.54", "3.60"]
    assert all(r["status"] == "fit" for r in rows)


@pytest.mark.parametrize("delay,status", [(1.5, "fit"), (30, "at_limit"), (40, "no_dip")])
def test_known_delay_and_search_limit(tmp_path, delay, status):
    path = tmp_path / "curve.csv"
    epoch = 2459800.0
    minutes = np.arange(-120, 121)
    # A dip outside the window can make the best local fit a brightening.
    flux = -0.04 * np.exp(-4 * np.log(2) * ((minutes - delay) / 48) ** 2)
    pd.DataFrame(dict(bjd_tdb=epoch + minutes / 1440, relative_flux=flux)).to_csv(path, index=False)
    original = path.read_bytes()
    (row,) = timings(path, 1, epoch, 48)
    assert path.read_bytes() == original
    assert row[4] == status
    if status == "fit":
        assert float(row[1]) == pytest.approx(epoch + delay / 1440, rel=0, abs=1e-6)
        assert float(row[2]) == pytest.approx(90, abs=0.1)
        assert float(row[3]) == pytest.approx(4, abs=0.01)
    else:
        assert row[1:4] == ("", "", "")


def test_rejects_bad_input(tmp_path):
    path = tmp_path / "curve.csv"
    data = pd.DataFrame(
        dict(bjd_tdb=2459800 + np.arange(20) / 1440, relative_flux=np.linspace(0, 0.01, 20))
    )
    data.to_csv(path, index=False)
    with pytest.raises(ValueError, match="No covered eclipses"):
        timings(path, 1, 2459800, 48)
    with pytest.raises(ValueError, match="positive period"):
        timings(path, 0, 2459800, 48)
    with pytest.raises(ValueError, match="width"):
        timings(path, 1, 2459800, -1)
    data.iloc[::-1].to_csv(path, index=False)
    with pytest.raises(ValueError, match="increasing"):
        timings(path, 1, 2459800, 48)
