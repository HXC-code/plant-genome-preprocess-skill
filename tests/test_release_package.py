"""发布包与 skill 镜像契约：新布局、零 bash、零 vendor、单 target 同步。"""
from __future__ import annotations

import json
import os
import subprocess
import sys
import zipfile
from pathlib import Path

import pytest

from pgci_preprocess import __version__

PROJECT_ROOT = Path(__file__).resolve().parents[1]
BUILDER = PROJECT_ROOT / "tools" / "build_release_package.py"
SYNC = PROJECT_ROOT / "tools" / "sync_skill_package.py"
if not BUILDER.is_file():
    pytest.skip("release tooling is only distributed with the full workflow", allow_module_level=True)


def test_release_archive_has_new_layout_and_no_legacy_chain(tmp_path: Path) -> None:
    output = tmp_path / "release.zip"
    result = subprocess.run(
        [sys.executable, str(BUILDER), "--output", str(output)],
        text=True, encoding="utf-8", capture_output=True, check=False,
    )
    assert result.returncode == 0, result.stdout + result.stderr
    with zipfile.ZipFile(output) as archive:
        names = set(archive.namelist())
        assert not archive.testzip()
        assert "wgdi_pipeline/README.md" in names
        assert "wgdi_pipeline/LICENSE" in names
        assert "wgdi_pipeline/THIRD_PARTY_NOTICES.md" in names
        assert "wgdi_pipeline/bin/wgdi_entry.py" in names
        assert "wgdi_pipeline/scripts/run_wgd_parallel.py" in names
        assert "wgdi_pipeline/requirements-wgdi-validated.txt" in names
        assert "wgdi_pipeline/code/src/pgci_preprocess/wgdi_run.py" in names
        assert "wgdi_pipeline/code/src/pgci_preprocess/wgdi_compat.py" in names
        assert "wgdi_pipeline/code/src/pgci_preprocess/scan.py" in names
        assert "wgdi_pipeline/code/src/pgci_preprocess/tandem.py" in names
        assert "wgdi_pipeline/resources/wgdi_scaffold_excluded.tsv" in names
        assert "wgdi_pipeline/code/tools/install_pal2nal.py" in names
        assert "wgdi_pipeline/PACKAGE_SHA256.tsv" in names
        assert "wgdi_pipeline/PACKAGE_INFO.json" in names
        # 旧 bash/PS1 链与 vendor 一律不进发布包。
        assert not any(name.endswith(".sh") for name in names)
        assert not any(name.endswith(".ps1") for name in names)
        assert not any("/vendor/" in name for name in names)
        assert not any("/extra_stages/" in name for name in names)
        assert "wgdi_pipeline/code/tools/generate_wgdi_configs.py" not in names
        info = json.loads(archive.read("wgdi_pipeline/PACKAGE_INFO.json").decode("utf-8"))
        assert info["file_count"] > 30
        assert info["name"] == "plant-genome-wgd-pipeline"

    recovered = tmp_path / "recovered"
    with zipfile.ZipFile(output) as archive:
        archive.extractall(recovered)
    env = {
        **os.environ,
        "PYTHONPATH": str(recovered / "wgdi_pipeline" / "code" / "src"),
        "PYTHONDONTWRITEBYTECODE": "1",
    }
    cli = subprocess.run(
        [sys.executable, "-m", "pgci_preprocess", "--version"],
        text=True, encoding="utf-8", capture_output=True, check=False, env=env,
    )
    assert cli.returncode == 0, cli.stdout + cli.stderr
    assert cli.stdout.strip()


def test_skill_mirror_syncs_and_check_has_no_drift(tmp_path: Path) -> None:
    pipeline = tmp_path / "skill" / "pipeline"
    result = subprocess.run(
        [sys.executable, str(SYNC), "--target", str(pipeline)],
        text=True, encoding="utf-8", capture_output=True, check=False,
    )
    assert result.returncode == 0, result.stdout + result.stderr
    assert (pipeline / "bin" / "wgdi_entry.py").is_file()
    assert (pipeline / "code" / "src" / "pgci_preprocess" / "wgdi_run.py").is_file()
    assert (pipeline / "code" / "resources" / "species_abbreviations.tsv").is_file()
    assert (pipeline / "resources" / "wgdi_scaffold_excluded.tsv").is_file()
    assert f'version = "{__version__}"' in (
        pipeline / "code" / "pyproject.toml"
    ).read_text(encoding="utf-8")
    assert not (pipeline / "vendor").exists()
    assert not (pipeline / "run_homology.sh").exists()

    # 本地工具缓存不算漂移，同步也不得删除它们。
    cache = pipeline / "code" / ".pytest_cache" / "v" / "cache"
    cache.mkdir(parents=True)
    (cache / "lastfailed").write_text("{}", encoding="utf-8")
    egg_info = pipeline / "code" / "src" / "pgci_preprocess.egg-info"
    egg_info.mkdir()
    (egg_info / "PKG-INFO").write_text("metadata\n", encoding="utf-8")
    check = subprocess.run(
        [sys.executable, str(SYNC), "--target", str(pipeline), "--check"],
        text=True, encoding="utf-8", capture_output=True, check=False,
    )
    assert check.returncode == 0, check.stdout + check.stderr
    resync = subprocess.run(
        [sys.executable, str(SYNC), "--target", str(pipeline)],
        text=True, encoding="utf-8", capture_output=True, check=False,
    )
    assert resync.returncode == 0, resync.stdout + resync.stderr
    assert (cache / "lastfailed").is_file()
    assert (egg_info / "PKG-INFO").is_file()