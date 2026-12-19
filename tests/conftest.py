"""Separate the tests requiring the archived spectra, pixels or offline viewers."""

import pytest

from eclipsetiming.core import DERIVED


@pytest.fixture(scope="session")
def replay_data():
    if not any(DERIVED.glob("*.npz")):
        pytest.skip("Requires the local replay bundle. See docs/reproduce.md.")
