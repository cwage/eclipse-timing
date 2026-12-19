"""Check the local links in the living notes. Keep the historical notebook intact."""

import re
from pathlib import Path
from urllib.parse import unquote, urlsplit

ROOT = Path(__file__).resolve().parents[1]
LINK = re.compile(r"\]\(([^\s)]+)\)")
HEADING = re.compile(r"^#{1,6} +(.+)$", flags=re.M)


def anchors(text):
    return {re.sub(r"[^\w\- ]", "", h.strip().lower()).replace(" ", "-") for h in HEADING.findall(text)}


def check(root=ROOT):
    notes = [root / "README.md", root / "MORNING.md", *sorted((root / "docs").glob("*.md"))]
    notes.extend(sorted((root / "stereo").glob("*.md")))
    count = 0
    broken = []
    for file in notes:
        for ref in LINK.findall(file.read_text()):
            u = urlsplit(ref)
            if u.scheme in ("http", "https"):
                continue
            dest = (file.parent / unquote(u.path)).resolve() if u.path else file
            count += 1
            if u.scheme or u.netloc or not dest.is_relative_to(root) or not dest.exists():
                broken.append((file.name, ref, "path"))
            elif (
                u.fragment
                and dest.suffix == ".md"
                and unquote(u.fragment) not in anchors(dest.read_text())
            ):
                broken.append((file.name, ref, "anchor"))
    if broken:
        raise SystemExit("\n".join(str(b) for b in broken))
    print(f"Verified {count} local links in {len(notes)} notes")


if __name__ == "__main__":
    check()
