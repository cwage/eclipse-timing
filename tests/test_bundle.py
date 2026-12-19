"""The data sidecar is optional for readers and mandatory for an exact replay."""

import csv
from hashlib import sha256

import pytest

from tools import inventory
from tools.bundle import contents, package, unpack
from tools.portable import TOP, build

SPECTRA = {name: b"sample spectrum" for name in inventory.CHECKOUT_SPECTRA}
PAYLOADS = {
    **SPECTRA,
    "data/derived/test.npz": b"synthetic measurement",
    "eclipses.html": b"offline viewer",
}


def checkout(root, files=None):
    (root / "data/derived").mkdir(parents=True)
    with (root / "data/manifest.csv").open("w") as stream:
        writer = csv.writer(stream)
        writer.writerow(["product", "path", "bytes", "sha256"])
        for name, value in PAYLOADS.items():
            writer.writerow(
                [
                    "viewer" if name.endswith("html") else "portable",
                    name,
                    len(value),
                    sha256(value).hexdigest(),
                ]
            )
    for name, value in (files or {}).items():
        (root / name).write_bytes(value)
    return root


def test_bundle_round_trip(tmp_path):
    source = checkout(tmp_path / "src", PAYLOADS)
    dest = checkout(tmp_path / "dst", SPECTRA)
    original = {name: (dest / name).stat().st_ino for name in SPECTRA}
    archive = tmp_path / "one.tar.gz"
    package(archive, source)
    second = tmp_path / "two.tar.gz"
    package(second, source)
    assert archive.read_bytes() == second.read_bytes()
    unpack(archive, dest, restore=True)
    before = (dest / "eclipses.html").stat().st_ino
    unpack(archive, dest, restore=True)
    assert (dest / "eclipses.html").stat().st_ino == before
    assert {name: (dest / name).stat().st_ino for name in SPECTRA} == original
    assert {name: (dest / name).read_bytes() for name in PAYLOADS} == PAYLOADS


@pytest.mark.parametrize("failure", ["wrong_hash", "incomplete", "extra", "different_local"])
def test_error_does_not_install_or_overwrite(tmp_path, failure):
    src = checkout(tmp_path / "src", PAYLOADS)
    dest = checkout(tmp_path / "dest")
    archive = tmp_path / "data.tar.gz"
    files = {name: src / name for name in PAYLOADS}
    if failure == "wrong_hash":
        files["eclipses.html"].write_bytes(b"X" * len(PAYLOADS["eclipses.html"]))
    if failure == "incomplete":
        files.pop("eclipses.html")
    if failure == "extra":
        files["extra"] = src / "eclipses.html"
    if failure == "different_local":
        (dest / "eclipses.html").write_bytes(b"keep")
    build(archive, {f"{TOP}/{n}": p for n, p in files.items()})
    with pytest.raises((FileExistsError, ValueError)):
        unpack(archive, dest, restore=True)
    assert not (dest / "data/derived/test.npz").exists()
    if failure == "different_local":
        assert (dest / "eclipses.html").read_bytes() == b"keep"
    else:
        assert not (dest / "eclipses.html").exists()


def test_manifest_paths_checked(tmp_path):
    dest = checkout(tmp_path / "dest")
    (dest / "eclipses.html").symlink_to(tmp_path / "never-created")
    with pytest.raises(ValueError, match="Unexpected path"):
        contents(dest)


def test_absent_and_partial_bundle_are_different(tmp_path, monkeypatch):
    dest = checkout(tmp_path / "dest", SPECTRA)
    monkeypatch.setattr(inventory, "ROOT", dest)
    manifest = dest / "data/manifest.csv"
    inventory.verify(manifest, checkout=True)
    with pytest.raises(SystemExit, match="missing"):
        inventory.verify(manifest)
    (dest / "eclipses.html").write_bytes(PAYLOADS["eclipses.html"])
    with pytest.raises(SystemExit, match="missing"):
        inventory.verify(manifest, checkout=True)


@pytest.mark.parametrize("tic", [360951739, 289095474])
def test_checkout_checks_spectra_without_the_bundle(tmp_path, monkeypatch, tic):
    name = f"data/derived/spectra-{tic}.npz"
    dest = checkout(tmp_path / "dest", {k: v for k, v in SPECTRA.items() if k != name})
    monkeypatch.setattr(inventory, "ROOT", dest)
    manifest = dest / "data/manifest.csv"
    assert name in SPECTRA
    assert not inventory.has_replay_files(inventory.records(manifest))
    with pytest.raises(SystemExit, match=f"{tic}.npz is missing"):
        inventory.verify(manifest, checkout=True)
    (dest / name).write_bytes(b"x" * len(SPECTRA[name]))
    with pytest.raises(SystemExit, match=f"{tic}.npz differs"):
        inventory.verify(manifest, checkout=True)
