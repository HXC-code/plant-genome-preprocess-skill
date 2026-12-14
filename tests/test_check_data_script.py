"""数据验收走包 CLI（``validate``），不再依赖 0check_data.sh。"""
from __future__ import annotations

import os
import subprocess
import sys
from pathlib import Path

from tests.support import build_validation_project

SRC = Path(__file__).resolve().parents[1] / "src"


def _cli(*args: str) -> subprocess.CompletedProcess[str]:
    env = {
        **os.environ,
        "PYTHONPATH": str(SRC) + os.pathsep + os.environ.get("PYTHONPATH", ""),
        "PYTHONIOENCODING": "utf-8",
    }
    return subprocess.run(
        [sys.executable, "-m", "pgci_preprocess", *args],
        text=True, encoding="utf-8", errors="replace",
        capture_output=True, check=False, env=env, timeout=120,
    )


def test_validate_passes_canonical_manifest_without_compat_links(tmp_path: Path) -> None:
    paths = build_validation_project(tmp_path, compatible_links=False)
    result = _cli("validate", "--project-root", str(paths["workspace"]), "--no-compat-links")
    assert result.returncode == 0, result.stdout + result.stderr
    assert "1 PASS / 0 FAIL" in result.stdout


def test_validate_fails_empty_manifest(tmp_path: Path) -> None:
    paths = build_validation_project(tmp_path, species_count=0)
    result = _cli("validate", "--project-root", str(paths["workspace"]))
    assert result.returncode == 1
    assert "0 PASS" in result.stdout or "ERROR" in result.stderr