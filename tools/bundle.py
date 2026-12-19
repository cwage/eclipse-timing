"""Carry arrays and generated viewers separately from the source checkout."""

import argparse
import shutil
import tarfile
import tempfile
from pathlib import Path

from .inventory import ROOT, bundled, checksum, records
from .portable import TOP, build

DEFAULT = ROOT / "dist/eclipse-timing-data-2026-12-19.tar.gz"


def contents(root):
    members = {}
    for row in records(root / "data/manifest.csv"):
        if not bundled(row):
            continue
        filename = row["path"]
        dest = root / filename
        allowed = (
            dest.parent == root / "data/derived" and dest.suffix == ".npz"
            if row["product"] == "portable"
            else filename in ("eclipses.html", "bursts.html")
        )
        if not allowed or dest.is_symlink() or dest.resolve() != dest:
            raise ValueError(f"Unexpected path in manifest: {filename}")
        members[f"{TOP}/{filename}"] = (dest, int(row["bytes"]), row["sha256"])
    if not members:
        raise ValueError("Missing data entries")
    return dict(sorted(members.items()))


def matches(p, size, sha):
    return p.is_file() and not p.is_symlink() and p.stat().st_size == size and checksum(p) == sha


def unpack(archive, root, *, restore):
    """Check every member against Git before creating any missing working files."""
    expected = contents(root)
    pending = []
    with tempfile.TemporaryDirectory(prefix=".bundle-", dir=root) as tmp:
        with tarfile.open(archive, "r|gz") as stream:
            for member in stream:
                if member.name not in expected or not member.isfile():
                    raise ValueError(f"Unexpected or repeated bundle entry: {member.name}")
                dest, size, sha = expected.pop(member.name)
                if member.size != size:
                    raise ValueError(f"Wrong file size: {member.name}")
                staged = Path(tmp) / dest.name
                source = stream.extractfile(member)
                if source is None:
                    raise ValueError(f"Unreadable archive member: {member.name}")
                with source, staged.open("xb") as output:
                    shutil.copyfileobj(source, output)
                if not matches(staged, size, sha):
                    raise ValueError(f"Digest mismatch: {member.name}")
                if dest.exists():
                    if not matches(dest, size, sha):
                        raise FileExistsError(f"Local file differs: {dest}")
                else:
                    pending.append((staged, dest))
        if expected:
            raise ValueError(f"Missing {len(expected)} bundle entries")
        if restore:
            for staged, dest in pending:
                dest.parent.mkdir(parents=True, exist_ok=True)
                dest.hardlink_to(staged)
    if restore:
        print(f"Restored {len(pending)} missing files without modifying existing files")
    print("Verified the data bundle against data/manifest.csv")


def package(archive, root):
    files = {}
    for key, (path, size, sha) in contents(root).items():
        if not matches(path, size, sha):
            raise ValueError(f"Missing or changed file: {path}")
        files[key] = path
    build(archive, files)
    unpack(archive, root, restore=False)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("action", choices=["build", "restore", "verify"])
    p.add_argument("--archive", type=Path, default=DEFAULT)
    args = p.parse_args()
    if args.action == "build":
        package(args.archive, ROOT)
    else:
        unpack(args.archive, ROOT, restore=args.action == "restore")
