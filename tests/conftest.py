"""Separate the tests requiring the archived spectra, pixels or offline viewers."""

import pytest

from tools import inventory


@pytest.fixture(scope="session")
def replay_data():
    if not inventory.has_replay_files(inventory.records(inventory.ROOT / "data/manifest.csv")):
        pytest.skip("Requires the local replay bundle. See docs/reproduce.md.")
