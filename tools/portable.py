"""Build a deterministic local copy containing the notes and compact scientific products."""

import argparse
import csv
import gzip
import hashlib
import os
import subprocess
import sys
import tarfile
import tempfile
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
TOP = "eclipse-timing"
DEFAULT = ROOT / "dist/eclipse-timing-with-stereo-2026-12-19.tar.gz"
HEAD = [
    ".gitattributes",
    ".gitignore",
    ".python-version",
    "Makefile",
    "pyproject.toml",
    "uv.lock",
    "README.md",
    "MORNING.md",
    "data/manifest.csv",
    "data/downloads.csv",
]
PATTERNS = ["src/eclipsetiming/*.py", "tests/*.py", "tools/*.py", "docs/*.md", "stereo/*.md"]
PATTERNS += ["src/eclipsetiming/*viewer.html", "src/eclipsetiming/*viewer.js"]
PRODUCTS = {
    "reference": ("data/reference", (".csv", ".md")),
    "literature": ("data/literature", (".csv",)),
    "portable": ("data/derived", (".csv", ".npz")),
    "figure": ("figures", (".png", ".html")),
    "viewer": (".", (".html",)),
    "model": ("results", (".csv",)),
}


def files():
    paths = {ROOT / k for k in HEAD}
    for pattern in PATTERNS:
        paths.update(ROOT.glob(pattern))
    with (ROOT / "data/manifest.csv").open() as stream:
        for r in csv.DictReader(stream):
            if r["product"] == "report":
                continue
            directory, extensions = PRODUCTS[r["product"]]
            p = ROOT / r["path"]
            if p.parent != ROOT / directory or p.suffix not in extensions:
                raise ValueError("Product outside the portable set")
            paths.add(p)
    if any(not p.is_file() or p.is_symlink() or p != p.resolve() for p in paths):
        raise ValueError("Expected ordinary project files")
    return {TOP + "/" + p.relative_to(ROOT).as_posix(): p for p in sorted(paths)}


def digest(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def build(archive, paths):
    archive.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.NamedTemporaryFile(dir=archive.parent) as out:
        with (
            gzip.GzipFile(filename="", mode="wb", mtime=0, fileobj=out, compresslevel=6) as binary,
            tarfile.open(fileobj=binary, mode="w|", format=tarfile.USTAR_FORMAT) as bundle,
        ):
            for name, p in paths.items():
                meta = tarfile.TarInfo(name)
                meta.size = p.stat().st_size
                meta.mode = 0o644
                meta.mtime = 0
                with p.open("rb") as stream:
                    bundle.addfile(meta, stream)
        out.flush()
        fingerprint = digest(Path(out.name))
        if archive.exists():
            if fingerprint != digest(archive):
                raise FileExistsError(f"Changed packet. Give a fresh output name instead of {archive}.")
        else:
            archive.hardlink_to(out.name)
    side = archive.with_name(archive.name + ".sha256")
    text = f"{fingerprint}  {archive.name}\n"
    if not side.exists() or side.read_text() != text:
        with side.open("x") as stream:
            stream.write(text)
    print(f"{archive}  {archive.stat().st_size} bytes  SHA256 {fingerprint}", flush=True)


def verify(archive, paths, replay):
    with tempfile.TemporaryDirectory(prefix="eclipse-compact-") as tmp:
        tree = Path(tmp)
        found = set()
        with tarfile.open(archive, "r:gz") as z:
            for entry in z:
                if entry.name in found or not entry.isfile() or entry.name not in paths:
                    raise ValueError("Unexpected archive member")
                found.add(entry.name)
                z.extract(entry, tree, filter="data")
                copy = tree / entry.name
                if digest(copy) != digest(paths[entry.name]):
                    raise ValueError(entry.name)
        if found != set(paths):
            raise ValueError("Missing archive members")
        print(f"Verified {len(found)} packaged files", flush=True)
        env = os.environ.copy()
        for k in ("MAKEFLAGS", "MFLAGS", "PYTHONPATH"):
            env.pop(k, None)
        commands = ["check"]
        if replay:
            commands.append("replay")
        subprocess.run(["make", f"VENV={sys.prefix}", *commands], cwd=tree / TOP, env=env, check=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=DEFAULT)
    parser.add_argument("--replay", action="store_true")
    parser.add_argument("--verify-only", action="store_true")
    args = parser.parse_args()
    paths = files()
    if not args.verify_only:
        build(args.out, paths)
    verify(args.out, paths, args.replay)
