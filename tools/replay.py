"""Rebuild every result in a disposable clean workspace using only the compact inputs."""

import os
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]


def replay():
    with tempfile.TemporaryDirectory(prefix="eclipse-replay-") as temp:
        run = Path(temp)
        for folder in ["src", "tests", "tools", "data/derived", "data/reference", "data/literature"]:
            shutil.copytree(
                ROOT / folder, run / folder, ignore=shutil.ignore_patterns("__pycache__", "*.pyc")
            )
        for name in ["Makefile", "pyproject.toml", "uv.lock", ".python-version", "data/manifest.csv"]:
            shutil.copyfile(ROOT / name, run / name)
        # No raw files or existing results. Run only the numerical, figure and hash checks.
        env = os.environ.copy()
        env.pop("MAKEFLAGS", None)
        env.pop("MFLAGS", None)
        subprocess.run(
            ["make", f"VENV={sys.prefix}", "analysis", "render", "test", "verify"],
            cwd=run,
            env=env,
            check=True,
        )
        print("Clean replay matches all archived products.")


if __name__ == "__main__":
    replay()
