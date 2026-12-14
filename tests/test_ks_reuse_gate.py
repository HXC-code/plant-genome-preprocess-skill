"""复用闸：产物只有在输入指纹与当前配置完全一致时才允许跳过。

这里守的是“绝不拿旧产物当新产物”的底线。历史上踩过四种坑，各有一条测试盯着：

* 发布目录有文件就跳过 —— 旧口径产物永远换不掉；
* 分片目录残留 .ks —— WGDI 把里面的对当“已算过”，结果静默沿用上一轮；
* icl 比 blast 旧 —— 改了参数，共线性还是上一份算的；
* 合并写到一半被杀 —— 半截 .ks 有行，被当成完整结果。
"""
from __future__ import annotations

import json
import sys
import time
from pathlib import Path

import pytest

from pgci_preprocess import wgdi_run

KS_HEADER = "id1\tid2\tka_NG86\tks_NG86\tka_YN00\tks_YN00\n"
KS_BODY = "a\tb\t0.1\t0.2\t0.1\t0.2\n"
PNG_MAGIC = b"\x89PNG\r\n\x1a\n"


def _runner(tmp_path: Path, **kwargs) -> wgdi_run.Runner:
    return wgdi_run.Runner(
        Path(sys.executable), 1, 1, 1, False, wgdi_run.TandemConfig(**kwargs)
    )


def _fixture(tmp_path: Path, monkeypatch: pytest.MonkeyPatch):
    order = "测试目_Testales"
    code = "Tst"
    work_root = tmp_path / "selfroot"
    pub_root = tmp_path / "pub"
    folder = work_root / order / code
    published = pub_root / order / code
    folder.mkdir(parents=True)
    published.mkdir(parents=True)

    (folder / f"{code}.blast.tf").write_text("blasty\n", encoding="utf-8")
    (folder / f"{code}.icl.tf").write_text(
        "# Alignment 1: score=1 pvalue=0.1 N=1 1&2 plus\na 1 b 1 1\n", encoding="utf-8"
    )
    (published / f"{code}.ks").write_text(KS_HEADER + KS_BODY, encoding="utf-8")
    (published / f"{code}.kp.png").write_bytes(PNG_MAGIC + b"\0" * 12000)

    monkeypatch.setattr(wgdi_run, "WORK_ROOT", work_root)
    monkeypatch.setattr(wgdi_run, "PUB_KS", pub_root)
    monkeypatch.setattr(wgdi_run, "PUB_DOT", pub_root)
    monkeypatch.setattr(wgdi_run, "MPL_CACHE", tmp_path / "mpl")
    monkeypatch.setattr(wgdi_run, "STATUS_PATH", tmp_path / "status.tsv")

    item = {"code": code, "order_dir": order, "bundle": str(tmp_path), "latin": "Latin"}
    return code, folder, published, item


def test_without_scope_product_is_never_reused(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """发布目录里有 .ks 和 kp.png，但没有 scope —— 必须重算。"""
    _code, _folder, _published, item = _fixture(tmp_path, monkeypatch)
    assert _runner(tmp_path).ks_is_current(item) is False


def test_matching_scope_allows_reuse(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    code, folder, published, item = _fixture(tmp_path, monkeypatch)
    runner = _runner(tmp_path)
    runner._write_scope(
        folder / f"{code}.ks.scope.json",
        {**runner._inputs(code, folder), "ks_sha256": wgdi_run._digest(published / f"{code}.ks")},
    )
    assert runner.ks_is_current(item) is True


def test_changed_tandem_length_invalidates_scope(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """改了 tandem_length，旧产物就不再代表当前口径。"""
    code, folder, published, item = _fixture(tmp_path, monkeypatch)
    base = _runner(tmp_path)
    base._write_scope(
        folder / f"{code}.ks.scope.json",
        {**base._inputs(code, folder), "ks_sha256": wgdi_run._digest(published / f"{code}.ks")},
    )
    assert base.ks_is_current(item) is True
    assert _runner(tmp_path, tandem_length=500).ks_is_current(item) is False


def test_replaced_published_ks_invalidates_scope(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """发布 .ks 被换成别的内容，哈希对不上就不复用。"""
    code, folder, published, item = _fixture(tmp_path, monkeypatch)
    runner = _runner(tmp_path)
    runner._write_scope(
        folder / f"{code}.ks.scope.json",
        {**runner._inputs(code, folder), "ks_sha256": wgdi_run._digest(published / f"{code}.ks")},
    )
    assert runner.ks_is_current(item) is True
    (published / f"{code}.ks").write_text(KS_HEADER + "c\td\t0.3\t0.4\t0.3\t0.4\n", encoding="utf-8")
    assert runner.ks_is_current(item) is False


def test_changed_input_invalidates_scope(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """共线性文件被重算过（指纹变化），旧 Ks 不能复用。"""
    code, folder, published, item = _fixture(tmp_path, monkeypatch)
    runner = _runner(tmp_path)
    runner._write_scope(
        folder / f"{code}.ks.scope.json",
        {**runner._inputs(code, folder), "ks_sha256": wgdi_run._digest(published / f"{code}.ks")},
    )
    assert runner.ks_is_current(item) is True
    time.sleep(0.02)
    (folder / f"{code}.icl.tf").write_text(
        "# Alignment 1: score=1 pvalue=0.1 N=1 1&2 plus\na 1 b 2 1\n", encoding="utf-8"
    )
    assert runner.ks_is_current(item) is False


def test_missing_kp_png_blocks_reuse(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    code, folder, published, item = _fixture(tmp_path, monkeypatch)
    runner = _runner(tmp_path)
    runner._write_scope(
        folder / f"{code}.ks.scope.json",
        {**runner._inputs(code, folder), "ks_sha256": wgdi_run._digest(published / f"{code}.ks")},
    )
    assert runner.ks_is_current(item) is True
    (published / f"{code}.kp.png").unlink()
    assert runner.ks_is_current(item) is False


def test_collinearity_stale_detection(tmp_path: Path) -> None:
    """icl 比 blast 旧 → 必须重算；比 blast 新 → 可以留。"""
    blast = tmp_path / "x.blast.tf"
    icl = tmp_path / "x.icl"
    blast.write_text("b\n", encoding="utf-8")
    time.sleep(0.02)
    icl.write_text("# Alignment 1\n", encoding="utf-8")
    assert wgdi_run.collinearity_is_stale(icl, blast) is False

    time.sleep(0.02)
    blast.write_text("b2\n", encoding="utf-8")
    assert wgdi_run.collinearity_is_stale(icl, blast) is True


def test_collinearity_stale_ignores_missing_files(tmp_path: Path) -> None:
    blast = tmp_path / "x.blast.tf"
    blast.write_text("b\n", encoding="utf-8")
    assert wgdi_run.collinearity_is_stale(tmp_path / "nope.icl", blast) is False
    assert wgdi_run.collinearity_is_stale(tmp_path / "nope.icl", tmp_path / "nope.blast") is False


# -- 合并结果复用：半截文件不得当完整结果 ---------------------------------- #


def _blocks(folder: Path) -> Path:
    path = folder / "Tst.icl.tf"
    path.write_text("# Alignment 1\n", encoding="utf-8")
    return path


def _merged_scope(folder: Path, blocks: Path, rows: object) -> None:
    (folder / "Tst.ks.merged.json").write_text(
        json.dumps({"collinearity": wgdi_run._stamp(blocks), "merged_rows": rows}),
        encoding="utf-8",
    )


def test_merged_rows_reused_when_count_matches(tmp_path: Path) -> None:
    """指纹一致、行数与记录相符 —— 允许跳过 YN00。"""
    folder = tmp_path / "w"
    folder.mkdir()
    blocks = _blocks(folder)
    (folder / "Tst.ks").write_text(
        KS_HEADER + KS_BODY + KS_BODY.replace("a\tb", "c\td"), encoding="utf-8"
    )
    _merged_scope(folder, blocks, 2)
    assert wgdi_run.merged_rows_if_current(folder, "Tst", blocks, False) == 2


def test_truncated_merged_ks_is_rejected(tmp_path: Path) -> None:
    """合并写到一半被杀：行数对不上就必须重算，不能拿半截去跑 -bi。"""
    folder = tmp_path / "w"
    folder.mkdir()
    blocks = _blocks(folder)
    (folder / "Tst.ks").write_text(KS_HEADER + KS_BODY, encoding="utf-8")
    _merged_scope(folder, blocks, 3916)
    assert wgdi_run.merged_rows_if_current(folder, "Tst", blocks, False) == 0


def test_merged_rows_rejected_when_collinearity_changed(tmp_path: Path) -> None:
    folder = tmp_path / "w"
    folder.mkdir()
    blocks = _blocks(folder)
    (folder / "Tst.ks").write_text(KS_HEADER + KS_BODY, encoding="utf-8")
    (folder / "Tst.ks.merged.json").write_text(
        json.dumps({"collinearity": "0:0", "merged_rows": 1}), encoding="utf-8"
    )
    assert wgdi_run.merged_rows_if_current(folder, "Tst", blocks, False) == 0


def test_force_ignores_merged_rows(tmp_path: Path) -> None:
    folder = tmp_path / "w"
    folder.mkdir()
    blocks = _blocks(folder)
    (folder / "Tst.ks").write_text(KS_HEADER + KS_BODY, encoding="utf-8")
    _merged_scope(folder, blocks, 1)
    assert wgdi_run.merged_rows_if_current(folder, "Tst", blocks, True) == 0


def test_merge_ks_leaves_no_part_file(tmp_path: Path) -> None:
    """原子写：成功合并后不留 .part，内容按 id1/id2 排序。"""
    shard = tmp_path / "shard.ks"
    shard.write_text(
        KS_HEADER + "c\td\t0.3\t0.4\t0.3\t0.4\na\tb\t0.1\t0.2\t0.1\t0.2\n",
        encoding="utf-8",
    )
    target = tmp_path / "out.ks"
    assert wgdi_run.merge_ks("Tst", [(0, shard)], target) == 2
    assert not (tmp_path / "out.ks.part").exists()
    assert target.read_text(encoding="utf-8").splitlines()[1].startswith("a\tb")


# -- 原始共线性：两层串联都不过滤 ------------------------------------------ #


def test_raw_icl_config_eats_uncleaned_blast(tmp_path: Path) -> None:
    """原始那份必须吃未清洗 blast，且写到独立 conf，不动 Ks 在读的 wgdi.conf。"""
    runner = _runner(tmp_path)
    (tmp_path / "wgdi.conf").write_text("[ks]\n", encoding="utf-8")
    conf = runner.write_raw_icl_config("Tst", tmp_path)
    assert conf.name == "wgdi_raw_icl.conf"
    text = conf.read_text(encoding="utf-8")
    assert "blast = Tst.blast\n" in text
    assert "blast.tf" not in text
    assert "savefile = Tst.icl.raw.part" in text
    assert (tmp_path / "wgdi.conf").read_text(encoding="utf-8") == "[ks]\n"


def test_publish_icl_ships_raw_and_filtered_only(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """交付目录只放原始与清洗后两份；中间态 .icl 不外发。"""
    code, folder, published, item = _fixture(tmp_path, monkeypatch)
    for suffix in (".icl", ".icl.raw", ".icl.tf"):
        (folder / f"{code}{suffix}").write_text("# Alignment 1\n", encoding="utf-8")
    _runner(tmp_path).publish_icl(item, folder)
    assert (published / f"{code}.icl.raw").is_file()
    assert (published / f"{code}.icl.tf").is_file()
    assert not (published / f"{code}.icl").exists()


# -- 共线性层复用 ---------------------------------------------------------- #


def test_icl_scope_reuse(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    """共线性层也认指纹：配置或源头 blast 变了，旧的 .icl.tf 不能继续用。"""
    code, folder, _published, _item = _fixture(tmp_path, monkeypatch)
    runner = _runner(tmp_path)
    assert runner.icl_is_current(code, folder) is False

    runner._write_scope(
        folder / f"{code}.icl.scope.json", runner._icl_inputs(code, folder)
    )
    assert runner.icl_is_current(code, folder) is True

    assert _runner(tmp_path, tandem_length=500).icl_is_current(code, folder) is False


# -- 点图：发布图与输入对不上时必须重画 ------------------------------------ #


def test_dotplot_redraws_stale_work_png(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """工作目录留着旧图、发布图没有 scope —— 必须重画，不能把它再发布一次。

    否则 ``wgdi -d`` 被 ``valid_png`` 拦住，只做一次拷贝就写 scope，
    scope 声称的输入与实际画图用的 blast 根本没关系。
    """
    code, folder, published, item = _fixture(tmp_path, monkeypatch)
    (folder / f"{code}.png").write_bytes(PNG_MAGIC + b"\0" * 12000)
    calls: list[str] = []

    def fake_wgdi(self, stage, conf, workdir, log_path, extra=None):
        calls.append(stage)
        if stage == "-d":
            (folder / f"{code}.png").write_bytes(PNG_MAGIC + b"\2" * 12000)
        return 0

    monkeypatch.setattr(wgdi_run.Runner, "wgdi", fake_wgdi)
    monkeypatch.setattr(
        wgdi_run.Runner, "prepare", lambda self, it: (folder, folder / "wgdi.conf")
    )
    monkeypatch.setattr(wgdi_run.Runner, "ensure_blast", lambda self, c, f: None)
    _runner(tmp_path, source_clean=False).dotplot(item)

    assert calls == ["-d"], "有旧图也必须重画"
    assert (published / f"{code}.png").is_file()
    assert (folder / f"{code}.dotplot.scope.json").is_file()


def test_build_env_keeps_system32_on_windows(monkeypatch: pytest.MonkeyPatch) -> None:
    """PATH 缺 System32 会让每对基因慢 40 倍，必须补齐。

    真实事故：链式脚本启动的 Ks 进程 PATH 里没有 System32，``cmd.exe`` 的
    AutoRun 钩子每对基因报一次 "DOSKEY 不是内部或外部命令"，分片速率从
    3.4 对/秒塌到 0.087 对/秒，却既不报错也不失败。
    """
    if wgdi_run.os.name != "nt":
        pytest.skip("Windows 专有")
    root = wgdi_run.os.environ.get("SystemRoot") or r"C:\Windows"
    sys32 = wgdi_run.os.path.join(root, "System32")
    monkeypatch.setenv("PATH", r"D:\Git\usr\bin")
    fixed = wgdi_run._ensure_system_dirs(wgdi_run.os.environ["PATH"])
    parts = [p.rstrip("\\/").lower() for p in fixed.split(wgdi_run.os.pathsep)]
    assert sys32.lower() in parts
    assert parts[0] == r"d:\git\usr\bin", "调用方给的顺序不能被打乱"


def test_ensure_system_dirs_idempotent() -> None:
    """已包含系统目录时不重复追加，避免 PATH 越跑越长。"""
    if wgdi_run.os.name != "nt":
        pytest.skip("Windows 专有")
    once = wgdi_run._ensure_system_dirs(r"D:\Git\usr\bin")
    twice = wgdi_run._ensure_system_dirs(once)
    assert once == twice
