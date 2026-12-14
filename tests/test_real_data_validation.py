from __future__ import annotations

import json
import os
import subprocess
import sys
from pathlib import Path

import pytest


PROJECT_ROOT = Path(__file__).resolve().parents[1]
BUILD_FIXTURE = PROJECT_ROOT / "tools" / "build_wgdi_smoke_fixture.py"
COLLECT_REAL = PROJECT_ROOT / "tools" / "collect_real_data_validation.py"
if not BUILD_FIXTURE.is_file():
    pytest.skip("real-data tooling is only distributed with the full workflow", allow_module_level=True)


def _bundle(root: Path, code: str) -> Path:
    bundle = root / code
    bundle.mkdir(parents=True)
    rows = []
    pep = []
    cds = []
    for index in range(1, 11):
        gene = f"{code}1g{index:04d}"
        start = 100 + index * 300
        rows.append(f"1\t{gene}\t{start}\t{start + 89}\t+\t{index}\t{gene}\n")
        pep.append(f">{gene}\n{'M' * 30}\n")
        cds.append(f">{gene}\n{'ATG' * 30}\n")
    (bundle / f"{code}.new.gff").write_text("".join(rows), encoding="utf-8")
    (bundle / f"{code}.lens").write_text("1\t50000\t10\n", encoding="utf-8")
    (bundle / f"{code}.pep").write_text("".join(pep), encoding="utf-8")
    (bundle / f"{code}.cds").write_text("".join(cds), encoding="utf-8")
    return bundle


def test_fixture_builder_outputs_lab_root_layout(tmp_path: Path) -> None:
    order = tmp_path / "source" / "测试目_Testales"
    _bundle(order, "Aaa")
    _bundle(order, "Bbb")
    output = tmp_path / "fixture"
    env = {**os.environ, "PYTHONIOENCODING": "utf-8"}
    result = subprocess.run(
        [
            sys.executable, str(BUILD_FIXTURE),
            "--data-root", str(order),
            "--max-genes", "5",
            "--output-root", str(output),
        ],
        text=True, encoding="utf-8", capture_output=True, check=False, env=env,
    )
    assert result.returncode == 0, result.stdout + result.stderr
    bundle = output / "02_processed_data" / "测试目_Testales" / "Aaa"
    assert (bundle / "Aaa.new.gff").read_text(encoding="utf-8").count("\n") == 5
    assert (bundle / "Aaa.lens").read_text(encoding="utf-8") == "1\t50000\t5\n"
    assert (output / "01_data").is_dir()
    assert (output / "04_wgdi").is_dir()
    manifest = json.loads((output / "fixture_manifest.json").read_text(encoding="utf-8"))
    assert manifest["selection"]["method"] == "real preprocessing output subset"
    assert {item["code"] for item in manifest["selection"]["species"]} == {"Aaa", "Bbb"}


def test_real_validation_collector_combines_project_and_smoke_receipt(
    tmp_path: Path,
) -> None:
    project = tmp_path / "project"
    resources = project / "resources"
    analysis = project / "analysis_v2" / "Ttt"
    resources.mkdir(parents=True)
    analysis.mkdir(parents=True)
    (resources / "wgdi_v2_index.tsv").write_text(
        "show_id\tcode\tspecies\taccession\twgdi_ready\tqc\n"
        "1\tTtt\tTestus plantus\tGCF_TEST\t"
        "yes\tanalysis_v2/Ttt/Ttt.qc.json\n",
        encoding="utf-8",
    )
    (project / "data-validation-report.tsv").write_text(
        "code\tstatus\tgenes\tsequences\nTtt\tPASS\t10\t1\n",
        encoding="utf-8",
    )
    (resources / "naming_audit.tsv").write_text(
        "show_id\tcode\tstatus\n1\tTtt\tPASS\n",
        encoding="utf-8",
    )
    (analysis / "Ttt.qc.json").write_text(
        json.dumps(
            {
                "n_genes": 12,
                "n_transcripts": 14,
                "n_representative_genes": 11,
                "rejection_counts": {"alternative_isoform": 3},
                "inputs": {
                    role: {"sha256": role * 8}
                    for role in ("gff", "cds", "pep", "genome")
                },
            }
        ),
        encoding="utf-8",
    )
    smoke = tmp_path / "smoke.json"
    smoke.write_text(
        json.dumps(
            {
                "status": "PASS",
                "fixture": str(tmp_path / "fixture"),
                "results": [{"code": "Ttt", "ok": True}],
            }
        ),
        encoding="utf-8",
    )
    output = tmp_path / "real-report.json"
    result = subprocess.run(
        [
            sys.executable, str(COLLECT_REAL),
            "--project-root", str(project),
            "--smoke-report", str(smoke),
            "--output", str(output),
        ],
        text=True, encoding="utf-8", capture_output=True, check=False,
    )
    assert result.returncode == 0, result.stdout + result.stderr
    report = json.loads(output.read_text(encoding="utf-8"))
    assert report["status"] == "PASS"
    assert report["species"][0]["wgdi_genes"] == 10