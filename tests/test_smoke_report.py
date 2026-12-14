"""冒烟验收逻辑（run_wgdi_smoke.collect_report）：产物齐全才 PASS。"""
from __future__ import annotations

import importlib.util
import json
from pathlib import Path

import pytest

PROJECT_ROOT = Path(__file__).resolve().parents[1]
SMOKE = PROJECT_ROOT / "tools" / "run_wgdi_smoke.py"
if not SMOKE.is_file():
    pytest.skip("WGDI smoke tools are only distributed with the full workflow", allow_module_level=True)

spec = importlib.util.spec_from_file_location("run_wgdi_smoke", SMOKE)
smoke = importlib.util.module_from_spec(spec)
spec.loader.exec_module(smoke)

PNG = b"\x89PNG\r\n\x1a\n" + b"x" * 11_000
KS = "id1\tid2\tka_NG86\tks_NG86\tka_YN00\tks_YN00\ng1\tg2\t0.1\t0.5\t0.1\t0.5\n"


def _fixture(root: Path) -> Path:
    pub = root / "04_wgdi" / "O" / "s1"
    pub.mkdir(parents=True)
    (root / "fixture_manifest.json").write_text(
        json.dumps({"selection": {"species": [{"code": "s1", "order_dir": "O"}]}}),
        encoding="utf-8",
    )
    for name in ("s1.png", "s1.kp.png", "s1.pf.png"):
        (pub / name).write_bytes(PNG)
    (pub / "s1.ks").write_text(KS, encoding="utf-8")
    return pub


def test_collect_report_passes_with_all_outputs(tmp_path: Path) -> None:
    root = tmp_path / "smoke"
    _fixture(root)
    assert smoke.collect_report(root) == 0
    report = json.loads((root / "smoke_report.json").read_text(encoding="utf-8"))
    assert report["status"] == "PASS"
    assert report["results"][0]["ks_rows"] == 1
    assert "04_wgdi/O/s1/s1.ks" in report["artifacts"]
    assert (root / "smoke_status.tsv").read_text(encoding="utf-8").startswith("status\tPASS")


def test_collect_report_fails_when_a_figure_is_missing(tmp_path: Path) -> None:
    root = tmp_path / "smoke"
    pub = _fixture(root)
    (pub / "s1.pf.png").unlink()
    assert smoke.collect_report(root) == 1
    report = json.loads((root / "smoke_report.json").read_text(encoding="utf-8"))
    assert report["status"] == "FAIL"


def test_collect_report_fails_on_empty_ks(tmp_path: Path) -> None:
    root = tmp_path / "smoke"
    pub = _fixture(root)
    (pub / "s1.ks").write_text(
        "id1\tid2\tka_NG86\tks_NG86\tka_YN00\tks_YN00\n", encoding="utf-8"
    )
    assert smoke.collect_report(root) == 1