"""新架构契约：单包 CLI、显式旗标、零写死路径、生产链零 bash。

取代旧的 generator↔bash/PS1 一致性断言（那条链已整体退役）。
"""
from __future__ import annotations

import os
import subprocess
import sys
from pathlib import Path

import pytest

CODE_ROOT = Path(__file__).resolve().parents[1]
WORKFLOW_ROOT = CODE_ROOT if (CODE_ROOT / "bin" / "wgdi_entry.py").is_file() else CODE_ROOT.parent
SRC = CODE_ROOT / "src"

DELEGATED = (
    "scan", "wgdi-run", "dotplot", "ks",
    "prepare-batch", "filter-tandem", "filter-tandem-pairs", "filter-icl",
    "inspect", "preprocess-species",
)
RETIRED_ENV = (
    "WGDI_TANDEM", "WGDI_SOURCE_TANDEM", "WGDI_MIN_BLOCK", "WGDI_SOURCE_MAX_INTERVENING",
)
LEGACY_ENTRIES = (
    "0check_data.sh", "1run_blast.sh", "1run_diamond.sh", "2run_pre_wgdi.sh",
    "3blast_to_wgdi.sh", "4run_wgdi_different.sh", "5run_wgdi_same.sh", "6run_wgdi.sh",
    "run_homology.sh", "run_all_wgdi_background.sh", "run_all_pipeline.ps1",
    "Run-WgdiProduction.ps1", "Resume-WgdiProduction.ps1",
    "bootstrap_wgdi.sh", "bootstrap_wgdi.ps1", "run_wsl_diamond.ps1",
    "bin/wgdi",
)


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


@pytest.mark.parametrize("command", DELEGATED)
def test_delegated_subcommands_expose_help(command: str) -> None:
    result = _cli(command, "--help")
    assert result.returncode == 0, result.stdout + result.stderr
    assert "usage:" in result.stdout


def test_thin_shells_forward_to_package() -> None:
    runner = WORKFLOW_ROOT / "scripts" / "run_wgd_parallel.py"
    text = runner.read_text(encoding="utf-8")
    assert "from pgci_preprocess.wgdi_run import main" in text
    assert len(text.splitlines()) <= 20
    driver = next(
        (
            candidate
            for candidate in (
                WORKFLOW_ROOT / "scripts" / "preprocess_complete_species.py",
                WORKFLOW_ROOT.parent / "preprocess" / "preprocess_complete_species.py",
            )
            if candidate.is_file()
        ),
        None,
    )
    if driver is None:
        pytest.skip("repo-level driver shell is not part of the release layout")
    text = driver.read_text(encoding="utf-8")
    assert "from pgci_preprocess.batch_driver import main" in text
    assert len(text.splitlines()) <= 20


def test_tandem_defaults_three_layers_on_and_env_switches_retired() -> None:
    from pgci_preprocess import wgdi_run

    cfg = wgdi_run.TandemConfig()
    assert cfg.block_filter is True
    assert cfg.source_clean is True
    assert cfg.max_intervening == 0
    assert cfg.tandem_length == 200
    for module in ("wgdi_run.py", "batch_driver.py", "tandem.py", "scan.py"):
        text = (SRC / "pgci_preprocess" / module).read_text(encoding="utf-8")
        for name in RETIRED_ENV:
            assert name not in text, f"{module} still reads retired env {name}"


def test_no_hardcoded_lab_paths_in_package() -> None:
    for path in sorted((SRC / "pgci_preprocess").glob("*.py")):
        text = path.read_text(encoding="utf-8").lower()
        assert "lab-task" not in text, f"hardcoded lab path in {path.name}"
        assert r"d:\anaconda" not in text and "d:/anaconda" not in text, (
            f"hardcoded interpreter path in {path.name}"
        )


def test_production_chain_is_bash_free() -> None:
    import re

    for name in LEGACY_ENTRIES:
        assert not (WORKFLOW_ROOT / name).exists(), f"legacy entry still present: {name}"
    text = (SRC / "pgci_preprocess" / "wgdi_run.py").read_text(encoding="utf-8")
    assert "bash" not in text.lower()
    assert re.search(r"\.sh\b", text) is None


def test_compat_binds_all_patches() -> None:
    pytest.importorskip("wgdi")
    from pgci_preprocess import wgdi_compat

    assert wgdi_compat.apply() is True
    from wgdi.block_ks import block_ks
    from wgdi.ks import ks
    from wgdi.ks_peaks import kspeaks
    from wgdi.peaksfit import peaksfit

    assert ks.run is wgdi_compat.ks_run
    assert ks.pair_kaks is wgdi_compat.ks_pair_kaks
    assert ks.align is wgdi_compat.ks_align
    assert ks.pal2nal is wgdi_compat.ks_pal2nal
    assert ks.run_yn00 is wgdi_compat.ks_run_yn00
    assert kspeaks.run is wgdi_compat.kspeaks_run
    assert peaksfit.run is wgdi_compat.peaksfit_run
    assert block_ks.__init__ is wgdi_compat.block_ks_init


def test_entry_is_thin_and_detects_vendor_route() -> None:
    entry = (WORKFLOW_ROOT / "bin" / "wgdi_entry.py").read_text(encoding="utf-8")
    assert "wgdi_compat" in entry
    assert "pal2nal_path" in entry  # vendor 路线探测标志


def test_scan_manifest_roundtrip_without_external_tools(tmp_path: Path) -> None:
    order = tmp_path / "测试目_Testales"
    for code in ("Tst", "Tst2"):
        bundle = order / code
        bundle.mkdir(parents=True)
        for suffix in (".pep", ".cds", ".new.gff", ".lens"):
            (bundle / f"{code}{suffix}").write_text("placeholder\n", encoding="utf-8")
    manifest = tmp_path / "selection.tsv"
    result = _cli("scan", "--data-root", str(order), "--out", str(manifest))
    assert result.returncode == 0, result.stdout + result.stderr
    lines = manifest.read_text(encoding="utf-8").splitlines()
    assert len(lines) == 3  # 表头 + 两个物种
    assert "Tst" in lines[1] and "Tst2" in lines[2]
    assert str(order / "Tst") in lines[1]

    # dry-run 只列物种：不要求 diamond/wgdi 解释器就位，也不要求实验根。
    result = _cli("wgdi-run", "--manifest", str(manifest), "--dry-run")
    assert result.returncode == 0, result.stdout + result.stderr
    assert "Tst" in result.stdout and "Tst2" in result.stdout


def test_lab_root_falls_back_to_cwd_when_package_outside_lab(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """净室场景：包安装在实验树外时，从 CWD 向上探测实验根（4.0.0 回归）。"""
    from pgci_preprocess import wgdi_run

    lab = tmp_path / "lab"
    (lab / "01_data").mkdir(parents=True)
    order = lab / "02_processed_data" / "测试目_Testales"
    bundle = order / "Tst"
    bundle.mkdir(parents=True)
    for suffix in (".pep", ".cds", ".new.gff", ".lens"):
        (bundle / f"Tst{suffix}").write_text("placeholder\n", encoding="utf-8")

    root_globals = (
        "LAB", "DATA_ROOT", "PUB_ROOT", "PUB_DOT", "PUB_KS", "WORK_ROOT",
        "BATCH", "LEGACY_WORK", "STATUS_PATH", "RUN_LOG", "MPL_CACHE",
    )
    for name in root_globals:
        monkeypatch.setattr(wgdi_run, name, None)

    # CWD 在实验树内：自动探测成功，--codes  dry-run 正常列出物种。
    monkeypatch.chdir(lab)
    assert wgdi_run.main(["--codes", "Tst", "--dry-run"]) == 0
    assert wgdi_run.LAB == lab

    # 探测也失败（CWD 不在任何实验树内）：给出明确指引而不是 AttributeError。
    for name in root_globals:
        monkeypatch.setattr(wgdi_run, name, None)

    def _no_root(start: Path) -> Path:
        raise SystemExit(f"找不到实验根目录：{start}")

    monkeypatch.setattr(wgdi_run, "_find_lab_root", _no_root)
    with pytest.raises(SystemExit) as exc:
        wgdi_run.main(["--codes", "Tst", "--dry-run"])
    assert exc.value.code == 2


def test_ks_and_blockinfo_read_filtered_collinearity(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """区块层提前过滤开启时 Ks 与 blockinfo 都指向 icl.tf；关闭时回退 icl。

    这是 4.1.0 的口径变更点：Ks 之前就把串联块整块删掉，``.ks`` 不再包含
    注定被 blockinfo 层丢掉的对。
    """
    from pgci_preprocess import wgdi_run

    monkeypatch.setattr(wgdi_run, "MPL_CACHE", tmp_path / "mpl")

    on = wgdi_run.Runner(Path(sys.executable), 1, 1, 1, False, wgdi_run.TandemConfig())
    text = on.write_config("Xxx", "Latin", tmp_path).read_text(encoding="utf-8")
    assert "pairs_file = Xxx.icl.tf" in text
    assert "collinearity = Xxx.icl.tf" in text

    off = wgdi_run.Runner(
        Path(sys.executable), 1, 1, 1, False, wgdi_run.TandemConfig(block_filter=False)
    )
    text = off.write_config("Xxx", "Latin", tmp_path).read_text(encoding="utf-8")
    assert "pairs_file = Xxx.icl\n" in text
    assert "collinearity = Xxx.icl\n" in text


def test_stage_choices_include_icl(capsys: pytest.CaptureFixture[str]) -> None:
    """``--stage`` 必须能单独停在共线性层：先确认块集合干净，再决定跑不跑 Ks。

    ``icl-raw`` 是另一个独立落点——完全未清洗的原始共线性，供对照清洗效果。
    """
    from pgci_preprocess import wgdi_run

    with pytest.raises(SystemExit) as exc:
        wgdi_run.main(["--help"])
    assert exc.value.code == 0
    out = capsys.readouterr().out
    assert "{dotplot,icl,icl-raw,ks,all}" in out


def test_reset_shard_outputs_drops_stale_ks_only(tmp_path: Path) -> None:
    """分片重跑前必须删掉上一轮的 .ks：WGDI 会把它当成“已算过”而跳过新对。"""
    from pgci_preprocess.wgdi_run import reset_shard_outputs

    shard = tmp_path / "ks_shard_1"
    shard.mkdir()
    (shard / "X.ks").write_text("id1\tid2\n", encoding="utf-8")
    (shard / "X.cds").write_text(">a\n", encoding="utf-8")
    (shard / "X.pep").write_text(">a\n", encoding="utf-8")

    reset_shard_outputs(shard, "X")

    assert not (shard / "X.ks").exists()
    assert (shard / "X.cds").is_file()
    assert (shard / "X.pep").is_file()


def test_merge_ks_order_is_canonical(tmp_path: Path) -> None:
    """分片完成顺序不影响合并结果：行按 (id1, id2) 排序且去重。"""
    from pgci_preprocess.wgdi_run import merge_ks

    header = "id1\tid2\tka_NG86\tks_NG86\tka_YN00\tks_YN00\n"
    shard_a = tmp_path / "ks_shard_1"
    shard_b = tmp_path / "ks_shard_2"
    for shard in (shard_a, shard_b):
        shard.mkdir()
    (shard_a / "X.ks").write_text(header + "g2\tg1\t0.1\t0.2\t0.1\t0.2\n", encoding="utf-8")
    (shard_b / "X.ks").write_text(
        header + "g1\tg2\t0.3\t0.4\t0.3\t0.4\ng2\tg1\t0.1\t0.2\t0.1\t0.2\n",
        encoding="utf-8",
    )
    out1, out2 = tmp_path / "m1.ks", tmp_path / "m2.ks"
    n1 = merge_ks("X", [(0, shard_a / "X.ks"), (0, shard_b / "X.ks")], out1)
    n2 = merge_ks("X", [(0, shard_b / "X.ks"), (0, shard_a / "X.ks")], out2)
    assert n1 == n2 == 2  # 重复对去重
    assert out1.read_bytes() == out2.read_bytes()
    assert out1.read_text(encoding="utf-8").splitlines()[1].startswith("g1\tg2")