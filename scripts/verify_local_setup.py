"""Verify AbParatope's lightweight local environment without ML training."""

from __future__ import annotations

import importlib.metadata
import platform
import shutil
import sys
from pathlib import Path

import Bio
import numpy
import pandas
import yaml

from abparatope import __version__

ROOT = Path(__file__).resolve().parents[1]


def main() -> int:
    print("AbParatope local development environment")
    print(f"Python: {sys.version.split()[0]} ({platform.platform()})")
    print(f"Package: {__version__}")
    print(f"NumPy: {numpy.__version__}")
    print(f"Pandas: {pandas.__version__}")
    print(f"Biopython: {Bio.__version__}")
    print(f"PyYAML: {yaml.__version__}")
    try:
        print(f"Kaggle CLI package: {importlib.metadata.version('kaggle')}")
    except importlib.metadata.PackageNotFoundError:
        print("Kaggle CLI package: NOT INSTALLED")
        return 1

    for name in ("project.yaml", "experiment.yaml", "compute.yaml"):
        path = ROOT / "configs" / name
        with path.open(encoding="utf-8") as stream:
            cfg = yaml.safe_load(stream)
        print(f"Config OK: {name} ({len(cfg)} top-level keys)")

    print(f"Kaggle executable: {shutil.which('kaggle') or 'NOT FOUND'}")
    print("No model training was performed locally.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
