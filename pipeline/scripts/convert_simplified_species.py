#!/usr/bin/env python3
"""Deprecated wrapper for legacy simplified/transcript-only conversion.

Capability now lives in ``pgci_preprocess convert`` (explicit format adapters
with no import-time monkeypatching).  The wrapper is kept so existing command
lines and notes continue to work.
"""

from __future__ import annotations

import sys
from pathlib import Path

SCRIPT_DIR = Path(__file__).resolve().parent
SRC_DIR = SCRIPT_DIR.parent / "plant-genome-resources" / "src"
if str(SRC_DIR) not in sys.path:
    sys.path.insert(0, str(SRC_DIR))

from pgci_preprocess.cli import main  # noqa: E402


def _legacy_argv() -> list[str]:
    argv = list(sys.argv[1:])
    if not argv or argv == ["--all"]:
        return ["convert", "--only-missing"]
    return ["convert", "--species", ",".join(argv)]


if __name__ == "__main__":
    print(
        "DEPRECATED: use `python -m pgci_preprocess convert --only-missing` "
        "or `python -m pgci_preprocess run`.",
        file=sys.stderr,
    )
    raise SystemExit(main(_legacy_argv()))
