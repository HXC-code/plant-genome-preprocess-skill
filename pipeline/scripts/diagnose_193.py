#!/usr/bin/env python3
"""Deprecated single-species diagnostic wrapper.

Use ``python -m pgci_preprocess audit --species 193 --json`` for the same
processed-QC view without reloading the legacy converter.
"""

from __future__ import annotations

import sys
from pathlib import Path

SCRIPT_DIR = Path(__file__).resolve().parent
PROJECT_ROOT = SCRIPT_DIR.parent / "plant-genome-resources"
SRC_DIR = PROJECT_ROOT / "src"
if str(SRC_DIR) not in sys.path:
    sys.path.insert(0, str(SRC_DIR))

from pgci_preprocess.cli import main  # noqa: E402


if __name__ == "__main__":
    print(
        "DEPRECATED: use `python -m pgci_preprocess audit --species 193 --json`.",
        file=sys.stderr,
    )
    raise SystemExit(main(["audit", "--species", "193", "--json"]))
