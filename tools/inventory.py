"""Write or verify reproducibility manifests for this local set of observations."""

import argparse
import csv
from hashlib import file_digest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
# The existing replay archive contains these too. Always verify the Git copies.
CHECKOUT_SPECTRA = {"data/derived/spectra-360951739.npz", "data/derived/spectra-289095474.npz"}
FOLDERS = {
    "reference": ("data/reference", ("*.csv", "README.md")),
    "literature": ("data/literature", ("*.csv",)),
    "portable": ("data/derived", ("*.npz", "*.csv")),
    "model": ("results", ("*.csv",)),
    "figure": ("figures", ("*.png", "free-period.html")),
    "viewer": (".", ("eclipses.html", "bursts.html")),
    "download": (
        "data/raw",
        (
            "*.fits",
            "*.txt",
            "*.tsv",
            "*.csv",
            "sectors-*.json",
            "qlp-query.json",
            "cohort/*.csv",
            "cohort/*.json",
            "cohort/*/*.fits",
            "literature/*.csv",
            "literature/*.zip",
            "stereo/*.csv",
            "stereo/*.tsv",
            "stereo/*.txt",
            "stereo/*.fts",
            "stereo/ktwo*.fits",
            "stereo/ktwo*.fits.gz",
            "stereo/cut/*.npz",
            "stereo/outside/*.hdr",
            "stereo/other/*.tsv",
            "stereo/other/*.fits.gz",
            "stereo/other/*.fits",
            "stereo/other/*.csv",
            "stereo/other/*.xml",
            "stereo/other/*.txt",
            "stereo/other/edenhofer-*.npz",
            "stereo/wise/*.csv",
            "stereo/controls/*.fits",
            "stereo/*-movers-*.json",
        ),
    ),
}


def checksum(file):
    with file.open("rb") as stream:
        return file_digest(stream, "sha256").hexdigest()


def write(manifest, raw, extend=False):
    existing: set[str] = set()
    if extend:
        verify(manifest)
        with manifest.open() as stream:
            existing = {r["path"] for r in csv.DictReader(stream)}
    paths = []
    for label, (folder, patterns) in FOLDERS.items():
        if raw != (label == "download"):
            continue
        files = sorted(p for pattern in patterns for p in (ROOT / folder).glob(pattern))
        if not files:
            raise FileNotFoundError(folder)
        for p in files:
            if p.is_symlink() or not p.is_file():
                raise ValueError(p)
            if str(p.relative_to(ROOT)) not in existing:
                paths.append((label, p.relative_to(ROOT), p.stat().st_size, checksum(p)))
    with manifest.open("a" if extend else "x", newline="") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        if not extend:
            writer.writerow(["product", "path", "bytes", "sha256"])
        writer.writerows(paths)


def bundled(row):
    return row["product"] == "viewer" or (row["product"] == "portable" and row["path"].endswith(".npz"))


def bundle_only(row):
    return bundled(row) and row["path"] not in CHECKOUT_SPECTRA


def has_replay_files(rows):
    """Even one archive-only file requires the full set to pass verification."""
    return any((ROOT / row["path"]).exists() for row in rows if bundle_only(row))


def records(manifest):
    with manifest.open() as stream:
        rows = list(csv.DictReader(stream))
    if not rows or len({r["path"] for r in rows}) != len(rows):
        raise ValueError("Empty or duplicate product manifest")
    return rows


def verify(manifest, checkout=False):
    # Keep old report hashes in the historical record. Markdown is the maintained edition.
    rows = [row for row in records(manifest) if row["product"] != "report"]
    if checkout and not has_replay_files(rows):
        required = [row for row in rows if not bundle_only(row)]
        print(f"Git checkout only. Restore {len(rows) - len(required)} files for full verification.")
        rows = required
    issues = []
    for row in rows:
        p = ROOT / row["path"]
        if p.is_symlink() or not p.resolve().is_relative_to(ROOT):
            raise ValueError("Invalid path in local manifest")
        if not p.is_file():
            issues.append(f"{row['path']} is missing")
        elif p.stat().st_size != int(row["bytes"]) or checksum(p) != row["sha256"]:
            issues.append(f"{row['path']} differs")
    if issues:
        raise SystemExit("\n".join(issues))
    print(f"Verified {len(rows)} entries in {manifest.name}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("action", choices=["write", "verify", "extend"])
    parser.add_argument("--raw", action="store_true")
    parser.add_argument("--checkout", action="store_true", help="Allow an entirely absent data bundle")
    args = parser.parse_args()
    if args.checkout and (args.raw or args.action != "verify"):
        parser.error("--checkout applies only to verification of the Git working tree")
    manifest = ROOT / "data" / ("downloads.csv" if args.raw else "manifest.csv")
    if args.action != "verify":
        write(manifest, args.raw, extend=args.action == "extend")
    verify(manifest, checkout=args.checkout)
