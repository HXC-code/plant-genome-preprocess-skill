#!/usr/bin/env python3
"""Deprecated wrapper for the historical batch converter.

The batch now runs through ``pgci_preprocess convert --only-missing`` using the
explicit GFF adapters and the shared finalize implementation.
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


def _legacy_argv() -> list[str]:
    status = PROJECT_ROOT.parents[2] / "01_DATA_DOWNLOAD" / "resources" / "current_gap_jobs.tsv"
    argv = [
        "convert",
        "--only-missing",
        "--exclude",
        "4579",
        "--status-table",
        str(status),
    ]
    ids = [item for item in sys.argv[1:] if not item.startswith("-")]
    if ids:
        argv.extend(["--species", ",".join(ids)])
    return argv


if __name__ == "__main__":
    print(
        "DEPRECATED: use `python -m pgci_preprocess convert --only-missing --exclude 4579`.",
        file=sys.stderr,
    )
    raise SystemExit(main(_legacy_argv()))
