#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""种内（自比对）WGDI 批处理：DIAMOND 自比对 → 点图 → 共线性 → Ks。

目录契约（与 ``02_processed_data`` 的目级布局一致，脚本自己扫盘，不读任何清单）::

    输入   02_processed_data/<中文目>_<拉丁目>/<缩写>/<缩写>.{pep,cds,new.gff,lens}
    交付   04_wgdi/<中文目>_<拉丁目>/<缩写>/<缩写>.png（点图）
           04_wgdi/<中文目>_<拉丁目>/<缩写>/<缩写>.{ks,bi.csv,bi.tf.csv,kp.png,pf.png,ks_summary.tsv}
    工作   06_reports/wgdi_work/self/<中文目>_<拉丁目>/<缩写>/

两个阶段互相独立、都可单独跑，也都能断点续跑：

    dotplot   DIAMOND 建库 + 自比对 → ``wgdi -d``
    ks        ``wgdi -icl`` → 区块层清洗（icl） → 分片 ``wgdi -ks`` → 合并
              → ``wgdi -bi`` → 区块层复核（blockinfo） → ``-c`` / ``-bk`` / ``-kp`` / ``-pf``

用法（包 CLI）::

    python -m pgci_preprocess wgdi-run --stage all --workers 4 --threads 4
    python -m pgci_preprocess ks --codes Ako,Aai
    python -m pgci_preprocess dotplot --limit 3 --force

旧入口 ``pipeline/scripts/run_wgd_parallel.py`` 是薄转发壳。串联清洗开关
全部走显式 CLI 旗标（--keep-tandem / --no-source-clean / --min-block /
--max-intervening / --tandem-length），不再读环境变量。
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
import math
import os
import shutil
import subprocess
import sys
import threading
import time
from concurrent.futures import ThreadPoolExecutor, as_completed
from dataclasses import dataclass
from pathlib import Path

from . import plot_labels, tandem, version
from .scan import (
    DEFAULT_SCAFFOLD_EXCLUDED,
    _is_inside_lab_tree,
    apply_filters,
    discover_species,
    load_manifest,
)

# --------------------------------------------------------------------------- #
# 路径：全部由脚本位置推出来，换机器/换盘符不用改代码
# --------------------------------------------------------------------------- #


def _find_lab_root(start: Path) -> Path:
    """按数据目录标记定位实验根，而不是数层级。"""

    for candidate in (start, *start.parents):
        if (candidate / "01_data").is_dir() and (candidate / "02_processed_data").is_dir():
            return candidate
    raise SystemExit(
        f"找不到实验根目录（需要同级存在 01_data 与 02_processed_data）：{start}"
    )


def _find_pipeline_root(pkg_dir: Path) -> Path:
    """Locate the pipeline root containing ``bin/wgdi_entry.py`` in nested or flat layouts."""
    for idx in (1, 2, 3):
        if len(pkg_dir.parents) > idx:
            candidate = pkg_dir.parents[idx]
            if (candidate / "bin" / "wgdi_entry.py").is_file():
                return candidate
    return pkg_dir.parents[2]


PKG_DIR = Path(__file__).resolve().parent
PIPELINE = _find_pipeline_root(PKG_DIR)

#: 实验根与全部数据/工作/交付路径：优先向上自动探测，探测不到时等 --lab-root 显式指定。
LAB: Path | None = None
DATA_ROOT: Path | None = None
PUB_ROOT: Path | None = None
PUB_DOT: Path | None = None
PUB_KS: Path | None = None
WORK_ROOT: Path | None = None
BATCH: Path | None = None
LEGACY_WORK: Path | None = None
STATUS_PATH: Path | None = None
RUN_LOG: Path | None = None
MPL_CACHE: Path | None = None

WGDI_ENTRY = PIPELINE / "bin" / "wgdi_entry.py"


@dataclass
class TandemConfig:
    """串联清洗开关。默认三层全开：源头严格相邻 + 区块容差 200 + WGDI 内部删除。"""

    block_filter: bool = True
    tandem_length: int = tandem.DEFAULT_TANDEM_LENGTH
    min_block: int = 0
    source_clean: bool = True
    max_intervening: int = 0


def _require_path(value: Path | None, label: str) -> Path:
    if value is None:
        raise RuntimeError(f"{label} 未初始化；请先通过 --lab-root 或 --output-dir 配置路径")
    return value


def _species_rel_dir(order_dir: str, code: str) -> Path:
    """Order-grouped layouts nest under <order_dir>/<code>; flat standalone bundles use <code>."""
    if order_dir and order_dir != code:
        return Path(order_dir) / code
    return Path(code)


def _pair_work_dir(prefix: str) -> Path:
    work_root = _require_path(WORK_ROOT, "WORK_ROOT")
    base = work_root.parent if work_root.name == "self" else work_root
    return base / "pairs" / prefix


def _pair_pub_dir(prefix: str) -> Path:
    return _require_path(PUB_KS, "PUB_KS") / "pairs" / prefix


def _configure_roots(lab: Path) -> None:
    """按显式实验根重设全部数据/工作/交付路径（skill 装到任意位置都能跑）。"""
    global LAB, DATA_ROOT, PUB_ROOT, PUB_DOT, PUB_KS, WORK_ROOT, BATCH, LEGACY_WORK
    global STATUS_PATH, RUN_LOG, MPL_CACHE
    LAB = lab
    DATA_ROOT = lab / "02_processed_data"
    PUB_ROOT = lab / "04_wgdi"
    PUB_DOT = PUB_ROOT
    PUB_KS = PUB_ROOT
    WORK_ROOT = lab / "06_reports" / "wgdi_work" / "self"
    BATCH = lab / "06_reports" / "wgdi_work" / "_self_batch"
    LEGACY_WORK = lab / "06_reports" / "wgdi_work" / "Auto_wgdi"
    STATUS_PATH = BATCH / "status.tsv"
    RUN_LOG = BATCH / "run.log"
    MPL_CACHE = lab / "06_reports" / "wgdi_work" / "_mplcache"


def _configure_standalone_roots(output_dir: Path, work_dir: Path | None = None) -> None:
    """脱离实验树运行：按显式输出目录与工作目录配置运行路径。"""
    global LAB, DATA_ROOT, PUB_ROOT, PUB_DOT, PUB_KS, WORK_ROOT, BATCH, LEGACY_WORK
    global STATUS_PATH, RUN_LOG, MPL_CACHE
    resolved_out = output_dir.resolve()
    resolved_work = work_dir.resolve() if work_dir else (resolved_out / "_work")
    LAB = None
    DATA_ROOT = None
    PUB_ROOT = resolved_out
    PUB_DOT = PUB_ROOT
    PUB_KS = PUB_ROOT
    WORK_ROOT = resolved_work
    BATCH = resolved_work / "_batch"
    LEGACY_WORK = None
    STATUS_PATH = BATCH / "status.tsv"
    RUN_LOG = BATCH / "run.log"
    MPL_CACHE = resolved_work / "_mplcache"


try:
    _configure_roots(_find_lab_root(PKG_DIR))
except SystemExit:
    pass  # 不在实验树内（如 skill 安装位置）：运行前必须显式 --lab-root


#: 外部工具：环境变量 → PATH → 报错指引。不写死任何盘符路径。
DIAMOND: Path | None = None
PERL_BIN: Path | None = None


def _resolve_diamond() -> Path:
    configured = os.environ.get("DIAMOND")
    if configured:
        path = Path(configured)
        if path.is_file():
            return path
        raise SystemExit(f"DIAMOND 环境变量指向的文件不存在：{configured}")
    found = shutil.which("diamond")
    if found:
        return Path(found)
    raise SystemExit(
        "找不到 diamond。请安装 DIAMOND 并加入 PATH，或设置 DIAMOND 环境变量指向可执行文件。"
    )


def _resolve_perl_bin() -> Path | None:
    configured = os.environ.get("WGDI_PERL_BIN")
    if configured:
        path = Path(configured)
        return path if path.is_dir() else None
    found = shutil.which("perl")
    return Path(found).parent if found else None

#: 需要逐个物种确认存在的四件套后缀。
SUFFIXES = (".pep", ".cds", ".new.gff", ".lens")
#: 出版级点图的最小体积；比这小的基本是空图或截断。
MIN_PNG_BYTES = 10_000
PNG_MAGIC = b"\x89PNG\r\n\x1a\n"

PRINT_LOCK = threading.Lock()
STATUS_LOCK = threading.Lock()


def log(message: str) -> None:
    emit(message, to_file=True)


def emit(message: str, *, to_file: bool) -> None:
    """打印一行；``to_file`` 为真时同时追加到批次运行日志。"""

    line = f"[{time.strftime('%Y-%m-%d %H:%M:%S')}] {message}"
    with PRINT_LOCK:
        print(line, flush=True)
        if to_file and RUN_LOG is not None:
            with RUN_LOG.open("a", encoding="utf-8") as handle:
                handle.write(line + "\n")


def record(row: dict[str, object]) -> None:
    fields = ["code", "order_dir", "stage", "status", "seconds", "detail"]
    status_path = _require_path(STATUS_PATH, "STATUS_PATH")
    with STATUS_LOCK:
        exists = status_path.exists()
        with status_path.open("a", encoding="utf-8", newline="") as handle:
            writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t")
            if not exists:
                writer.writeheader()
            writer.writerow({key: row.get(key, "") for key in fields})


# --------------------------------------------------------------------------- #
# 解释器与运行环境
# --------------------------------------------------------------------------- #


def _marker_python() -> Path | None:
    """读 ``pipeline/.wgdi_python``；兼容带 BOM 的写法。"""

    marker = PIPELINE / ".wgdi_python"
    if not marker.is_file():
        return None
    text = marker.read_text(encoding="utf-8-sig", errors="replace")
    for line in text.splitlines():
        line = line.strip()
        if line and not line.startswith("#"):
            return Path(line)
    return None


def _can_import_wgdi(python: Path) -> bool:
    try:
        done = subprocess.run(
            [str(python), "-c", "import wgdi"],
            stdout=subprocess.DEVNULL,
            stderr=subprocess.DEVNULL,
            timeout=90,
        )
    except (OSError, subprocess.SubprocessError):
        return False
    return done.returncode == 0


def resolve_python() -> Path:
    """按 显式环境变量 → .wgdi_python 标记 → 当前解释器 的顺序找能 import wgdi 的 Python。"""

    candidates: list[Path] = []
    if os.environ.get("WGDI_PYTHON"):
        candidates.append(Path(os.environ["WGDI_PYTHON"]))
    marker = _marker_python()
    if marker is not None:
        candidates.append(marker)
    candidates.append(Path(sys.executable))
    seen: set[str] = set()
    for candidate in candidates:
        key = str(candidate).casefold()
        if key in seen:
            continue
        seen.add(key)
        if candidate.is_file() and _can_import_wgdi(candidate):
            return candidate
    raise SystemExit(
        "找不到能 import wgdi 的 Python。请按 requirements-wgdi-validated.txt 安装锁定版本，"
        "并设置 WGDI_PYTHON 或修正 pipeline/.wgdi_python。"
    )


def build_env(python: Path) -> dict[str, str]:
    env = os.environ.copy()
    if PERL_BIN is not None and PERL_BIN.is_dir():
        env["PATH"] = str(PERL_BIN) + os.pathsep + env.get("PATH", "")
    env["PATH"] = _ensure_system_dirs(env.get("PATH", ""))
    mpl_cache = _require_path(MPL_CACHE, "MPL_CACHE")
    mpl_cache.mkdir(parents=True, exist_ok=True)
    env["MPLBACKEND"] = "Agg"
    env["MPLCONFIGDIR"] = str(mpl_cache)
    env["PYTHONUTF8"] = "1"
    env["PYTHONIOENCODING"] = "utf-8"
    return env


def _ensure_system_dirs(path: str) -> str:
    """Windows 下补齐系统目录，缺了会让每对基因慢一个数量级。

    WGDI 的 ``-ks`` 每对基因都要起 ``cmd.exe``（muscle 走 ``shell=True``）。
    ``cmd.exe`` 启动时执行注册表 AutoRun（常见是 conda 钩子），钩子里的
    ``DOSKEY`` 等命令依赖 ``System32``。PATH 里没有它时，每对基因都会走一遍
    失败回退，实测每分片从 3.4 对/秒掉到 0.087 对/秒——慢 40 倍，且只表现为
    日志里刷屏的 "DOSKEY 不是内部或外部命令"，不报错、不失败，极易被当成
    "大物种本来就慢"。

    这里只补不删：调用方给的顺序保持不变，系统目录追加在末尾。
    """
    if os.name != "nt":
        return path
    root = os.environ.get("SystemRoot") or r"C:\Windows"
    parts = [p for p in path.split(os.pathsep) if p]
    lowered = {p.rstrip("\\/").lower() for p in parts}
    for name in ("System32", ""):
        want = os.path.join(root, name) if name else root
        if want.rstrip("\\/").lower() not in lowered:
            parts.append(want)
            lowered.add(want.rstrip("\\/").lower())
    return os.pathsep.join(parts)


# --------------------------------------------------------------------------- #
# 物种发现：统一走 scan 模块（discover_species / apply_filters / load_manifest）
# --------------------------------------------------------------------------- #


# --------------------------------------------------------------------------- #
# 产物校验
# --------------------------------------------------------------------------- #


#: 产物复用闸的版本号。改指纹口径时把它加一，旧 scope 一律失效重算。
SCOPE_VERSION = 1


def _stamp(path: Path) -> str:
    """输入文件指纹：``size:mtime_ns``。大文件（blast 上 GB）不适合每次算哈希。"""
    try:
        stat = path.stat()
    except OSError:
        return ""
    return f"{stat.st_size}:{stat.st_mtime_ns}"


def _digest(path: Path) -> str:
    """输出文件指纹：SHA-256。产物只有几 MB，算得起，且能发现内容被换掉。"""
    try:
        handle = path.open("rb")
    except OSError:
        return ""
    hasher = hashlib.sha256()
    with handle:
        for chunk in iter(lambda: handle.read(1 << 20), b""):
            hasher.update(chunk)
    return hasher.hexdigest()


def valid_png(path: Path) -> bool:
    if not path.is_file() or path.stat().st_size < MIN_PNG_BYTES:
        return False
    try:
        with path.open("rb") as handle:
            return handle.read(8) == PNG_MAGIC
    except OSError:
        return False


def ks_rows(path: Path) -> int:
    """数 ``.ks`` 里真正算出来的行（有数值 Ks 的才算）。"""

    if not path.is_file() or path.stat().st_size == 0:
        return 0
    rows = 0
    try:
        with path.open(encoding="utf-8", errors="replace") as handle:
            header = handle.readline().rstrip("\n").split("\t")
            try:
                index = header.index("ks_NG86")
            except ValueError:
                return 0
            for line in handle:
                parts = line.rstrip("\n").split("\t")
                if len(parts) > index:
                    try:
                        float(parts[index])
                    except ValueError:
                        continue
                    rows += 1
    except OSError:
        return 0
    return rows


# --------------------------------------------------------------------------- #
# 单物种执行
# --------------------------------------------------------------------------- #


class Runner:
    def __init__(
        self,
        python: Path,
        threads: int,
        shards: int,
        timeout: int,
        force: bool,
        tandem_cfg: TandemConfig | None = None,
    ):
        self.python = python
        self.env = build_env(python)
        self.threads = threads
        self.shards = shards
        self.timeout = timeout
        self.force = force
        self.tandem_cfg = tandem_cfg or TandemConfig()
        self.failures: list[tuple[str, str, str]] = []
        self._fail_lock = threading.Lock()

    def _record_failure(self, code: str, stage: str, detail: str) -> None:
        with self._fail_lock:
            self.failures.append((code, stage, detail))

    # -- 基础 ------------------------------------------------------------- #

    def run(self, cmd: list[object], cwd: Path, log_path: Path) -> int:
        log_path.parent.mkdir(parents=True, exist_ok=True)
        with log_path.open("a", encoding="utf-8", errors="replace") as handle:
            handle.write(f"\n$ {' '.join(str(part) for part in cmd)}\n")
            handle.flush()
            try:
                done = subprocess.run(
                    [str(part) for part in cmd],
                    cwd=str(cwd),
                    env=self.env,
                    stdout=handle,
                    stderr=subprocess.STDOUT,
                    timeout=self.timeout,
                )
            except subprocess.TimeoutExpired:
                handle.write(f"\n[TIMEOUT] {self.timeout}s\n")
                return 124
        return done.returncode

    def wgdi(self, stage: str, conf: Path, cwd: Path, log_path: Path, extra: list[str] | None = None) -> int:
        return self.run(
            [self.python, "-u", WGDI_ENTRY, stage, conf.name, *(extra or [])],
            cwd, log_path,
        )

    def filter_icl(self, code: str, folder: Path) -> tuple[int, int, int]:
        """区块层提前落点：在 ``-ks`` 之前剔除串联重复共线性块，生成 ``{code}.icl.tf``。

        与 :meth:`filter_tandem` 同源——都调 ``tandem.is_tandem_block``，阈值只有
        一份。差别只在这道早，Ks 不必为注定要丢的块跑 muscle 和 YN00。关闭时删掉
        可能残留的 ``.icl.tf`` 并返回 (0, 0, 0)。
        """
        source = folder / f"{code}.icl"
        target = folder / f"{code}.icl.tf"
        cfg = self.tandem_cfg
        if not cfg.block_filter:
            if target.is_file():
                target.unlink()
            return 0, 0, 0
        total, removed, kept = tandem.filter_icl_blocks(
            str(source), str(target), cfg.tandem_length
        )
        with (folder / "filter_icl.log").open("a", encoding="utf-8") as handle:
            handle.write(f"icl filter: total={total} tandem_removed={removed} kept={kept}\n")
        return total, removed, kept

    def filter_tandem(self, code: str, folder: Path) -> tuple[int, int]:
        """生成 ``{code}.bi.tf.csv``：只去掉串联重复区块的 blockinfo。

        规则与 WGDI 的 ``remove_tandem`` 一致（同染色体且起止任一差 <= 200 个基因，
        单位是 WGDI 基因序，不是 bp）。直接调用包内算法，不起子进程。
        返回 (保留块数, 剔除块数)；过滤关闭时直接返回原始行数、0。

        上游 :meth:`filter_icl` 已经把串联块挡在 ``-ks`` 之外，所以这里正常情况
        下剔除数为 0，是幂等复核：万一 icl 头部解析失败漏了一块，这层兜住。
        """

        source = folder / f"{code}.bi.csv"
        target = folder / f"{code}.bi.tf.csv"
        cfg = self.tandem_cfg
        if not cfg.block_filter:
            if target.is_file():
                target.unlink()
            return 0, 0
        fieldnames, kept, removed, short = tandem.filter_blockinfo(
            str(source), cfg.tandem_length, cfg.min_block
        )
        tandem.write_blockinfo(str(target), fieldnames, kept)
        with (folder / "filter_tandem.log").open("a", encoding="utf-8") as handle:
            handle.write(
                f"tandem filter: total={len(kept) + removed + short} "
                f"tandem_removed={removed} short_removed={short} kept={len(kept)}\n"
            )
        return len(kept), removed + short

    def filter_tandem_pairs(self, code: str, folder: Path) -> tuple[int, int]:
        """源头级清洗：从 blast 剔除串联/近端同源基因对，生成 ``{code}.blast.tf``。

        作用于基因对层（``-icl``/``-d``/``-bi`` 的输入），与区块层 ``filter_tandem``
        独立。关闭时删除可能残留的 ``.blast.tf`` 并返回 (0, 0)。返回 (保留对数, 剔除对数)。
        """
        source = folder / f"{code}.blast"
        gff = folder / f"{code}.new.gff"
        target = folder / f"{code}.blast.tf"
        cfg = self.tandem_cfg
        if not cfg.source_clean:
            if target.is_file():
                target.unlink()
            return 0, 0
        total, removed, kept = tandem.filter_blast_pairs(
            str(source), str(gff), str(target), cfg.max_intervening
        )
        with (folder / "filter_tandem_pairs.log").open("a", encoding="utf-8") as handle:
            handle.write(f"tandem pairs filter: total={total} removed={removed} kept={kept}\n")
        return kept, removed

    # -- 输入与配置 ------------------------------------------------------- #

    def stage_inputs(self, bundle: Path, folder: Path, code: str) -> None:
        """把四件套放进工作目录：优先硬链接（同盘零成本），失败再复制。"""

        folder.mkdir(parents=True, exist_ok=True)
        for suffix in SUFFIXES:
            source = bundle / f"{code}{suffix}"
            target = folder / f"{code}{suffix}"
            if target.is_file():
                src_stat, dst_stat = source.stat(), target.stat()
                if (
                    src_stat.st_size == dst_stat.st_size
                    and dst_stat.st_mtime >= src_stat.st_mtime
                ):
                    continue
                target.unlink()
            try:
                os.link(source, target)
            except OSError:
                shutil.copy2(source, target)

    def write_config(self, code: str, latin: str, folder: Path) -> Path:
        conf = folder / "wgdi.conf"
        display_name = plot_labels.abbreviate(latin) or code
        # WGDI 的语义：tandem = false 表示“去掉串联重复区块”，true 表示保留。
        cfg = self.tandem_cfg
        tandem_value = "false" if cfg.block_filter else "true"
        tandem_length = cfg.tandem_length
        # peaksfit 没有 tandem 参数，只能喂过滤后的 blockinfo，否则等于没过滤。
        # blockks/kspeaks 同样改吃过滤后的表，保证交付图一律不含串联区块。
        filtered_blockinfo = f"{code}.bi.tf.csv" if cfg.block_filter else f"{code}.bi.csv"
        peaksfit_blockinfo = filtered_blockinfo
        # 源头清洗开启时，点图/共线性/blockinfo 改吃剔除串联同源对后的 blast。
        blast_file = f"{code}.blast.tf" if cfg.source_clean else f"{code}.blast"
        # 区块层提前落点：Ks 与 blockinfo 都吃剔除串联块后的共线性，这样 .ks
        # 一出生就不含注定要丢的基因对，下游不必再回筛。
        collinearity_file = f"{code}.icl.tf" if cfg.block_filter else f"{code}.icl"
        conf.write_text(
            f"""[dotplot]
blast = {blast_file}
gff1 = {code}.new.gff
gff2 = {code}.new.gff
lens1 = {code}.lens
lens2 = {code}.lens
genome1_name = {display_name}
genome2_name = {display_name}
multiple = 1
score = 100
evalue = 1e-5
repeat_number = 10
position = order
blast_reverse = false
ancestor_left = none
ancestor_top = none
markersize = 0.5
figsize = 10,10
savefig = {code}.png

[collinearity]
blast = {blast_file}
gff1 = {code}.new.gff
gff2 = {code}.new.gff
lens1 = {code}.lens
lens2 = {code}.lens
blast_reverse = false
multiple = 1
process = {self.threads}
evalue = 1e-5
score = 100
grading = 50,25,10
mg = 25,25
pvalue = 1
repeat_number = 10
position = order
savefile = {code}.icl.part

[ks]
cds_file = {code}.cds
pep_file = {code}.pep
align_software = muscle
pairs_file = {collinearity_file}
ks_file = {code}.ks

[blockinfo]
blast = {blast_file}
gff1 = {code}.new.gff
gff2 = {code}.new.gff
lens1 = {code}.lens
lens2 = {code}.lens
collinearity = {collinearity_file}
score = 100
evalue = 1e-5
repeat_number = 20
position = order
ks = {code}.ks
ks_col = ks_NG86
savefile = {code}.bi.csv

[correspondence]
blockinfo = {filtered_blockinfo}
lens1 = {code}.lens
lens2 = {code}.lens
tandem = {tandem_value}
tandem_length = {tandem_length}
pvalue = 0.2
block_length = 5
tandem_ratio = 0.5
multiple = 1
homo = -1,1
savefile = {code}.bi.c.csv

[blockks]
lens1 = {code}.lens
lens2 = {code}.lens
genome1_name = {display_name}
genome2_name = {display_name}
blockinfo = {filtered_blockinfo}
pvalue = 0.2
tandem = {tandem_value}
tandem_length = {tandem_length}
markersize = 1
area = 0,2
block_length = 5
figsize = 8,8
savefig = {code}.bk.png

[kspeaks]
blockinfo = {filtered_blockinfo}
pvalue = 0.2
tandem = {tandem_value}
block_length = 5
ks_area = 0,10
multiple = 1
homo = 0,1
fontsize = 9
area = 0,3
figsize = 10,6.18
savefig = {code}.kp.png
savefile = {code}.kp

[peaksfit]
blockinfo = {peaksfit_blockinfo}
mode = median
bins_number = 200
ks_area = 0,10
fontsize = 9
area = 0,3
figsize = 10,6.18
shadow = true
savefig = {code}.pf.png
""",
            encoding="utf-8",
            newline="\n",
        )
        return conf

    def ensure_blast(self, code: str, folder: Path) -> None:
        """建库 + 自比对；能复用旧工作目录的结果就不重算。

        早期批次把比对放在 ``06_reports/wgdi_work/Auto_wgdi/<缩写>_base/<缩写>/``，
        自比对结果与工作目录无关，直接硬链接过来，省掉一遍 DIAMOND。
        """

        pep = folder / f"{code}.pep"
        db = folder / f"{code}.dmnd"
        blast = folder / f"{code}.blast"
        if blast.is_file() and blast.stat().st_size > 0 and blast.stat().st_mtime >= pep.stat().st_mtime:
            return
        if LEGACY_WORK is not None:
            legacy = LEGACY_WORK / f"{code}_base" / code / f"{code}.blast"
            if legacy.is_file() and legacy.stat().st_size > 0 and legacy.stat().st_mtime >= pep.stat().st_mtime:
                if blast.is_file():
                    blast.unlink()
                try:
                    os.link(legacy, blast)
                except OSError:
                    shutil.copy2(legacy, blast)
                return
        log_path = folder / "diamond.log"
        diamond_bin = DIAMOND or _resolve_diamond()
        if not db.is_file() or db.stat().st_mtime < pep.stat().st_mtime:
            rc = self.run(
                [diamond_bin, "makedb", "--in", pep.name, "--db", code, "--threads", self.threads],
                folder,
                log_path,
            )
            if rc != 0:
                raise RuntimeError(f"diamond makedb 失败 rc={rc}")
        part = folder / f"{code}.blast.part"
        rc = self.run(
            [
                diamond_bin, "blastp",
                "--query", pep.name,
                "--db", code,
                "--out", part.name,
                "--outfmt", "6", "qseqid", "sseqid", "pident", "length", "mismatch",
                "gapopen", "qstart", "qend", "sstart", "send", "evalue", "bitscore",
                "--evalue", "1e-5",
                "--max-target-seqs", "20",
                "--threads", self.threads,
                "--block-size", "4",
                "--comp-based-stats", "0",
                "--very-sensitive",
            ],
            folder,
            log_path,
        )
        if rc != 0 or not part.is_file() or part.stat().st_size == 0:
            raise RuntimeError(f"diamond blastp 失败 rc={rc}")
        os.replace(part, blast)

    def prepare(self, item: dict[str, str]) -> tuple[Path, Path]:
        bundle = Path(item["bundle"])
        folder = _require_path(WORK_ROOT, "WORK_ROOT") / _species_rel_dir(item["order_dir"], item["code"])
        self.stage_inputs(bundle, folder, item["code"])
        conf = self.write_config(item["code"], item["latin"], folder)
        return folder, conf

    # -- 复用闸：只认指纹，不认“文件存在” ---------------------------------- #

    def _inputs(self, code: str, folder: Path) -> dict[str, object]:
        """当前配置 + 输入文件指纹。产物只有与这份指纹完全一致时才复用。

        只判断“文件在不在”会踩两个坑：一是旧口径产物永远看不出该重算，二是改了
        ``tandem_length`` 或 ``max_intervening`` 之后输入变了、产物却没变。
        """
        cfg = self.tandem_cfg
        blast = folder / (f"{code}.blast.tf" if cfg.source_clean else f"{code}.blast")
        collinearity = folder / (f"{code}.icl.tf" if cfg.block_filter else f"{code}.icl")
        return {
            "scope_version": SCOPE_VERSION,
            "pipeline_version": version.__version__,
            "source_clean": cfg.source_clean,
            "max_intervening": cfg.max_intervening,
            "block_filter": cfg.block_filter,
            "tandem_length": cfg.tandem_length,
            "blast": _stamp(blast),
            "collinearity": _stamp(collinearity),
        }

    @staticmethod
    def _read_scope(path: Path) -> dict[str, object]:
        try:
            return json.loads(path.read_text(encoding="utf-8"))
        except (OSError, ValueError):
            return {}

    @staticmethod
    def _write_scope(path: Path, payload: dict[str, object]) -> None:
        path.write_text(
            json.dumps(payload, ensure_ascii=False, indent=2, sort_keys=True) + "\n",
            encoding="utf-8",
        )

    def dotplot_is_current(self, item: dict[str, str]) -> bool:
        """点图能否复用：版本 + 源头清洗开关 + blast 指纹 + 发布图哈希，四样全中。"""
        code = item["code"]
        rel = _species_rel_dir(item["order_dir"], code)
        folder = _require_path(WORK_ROOT, "WORK_ROOT") / rel
        published = _require_path(PUB_DOT, "PUB_DOT") / rel / f"{code}.png"
        if not valid_png(published):
            return False
        scope = self._read_scope(folder / f"{code}.dotplot.scope.json")
        if not scope:
            return False
        payload = self._inputs(code, folder)
        for key in ("scope_version", "pipeline_version", "source_clean", "blast"):
            if scope.get(key) != payload[key]:
                return False
        return scope.get("png_sha256") == _digest(published)

    def ks_is_current(self, item: dict[str, str]) -> bool:
        """Ks 能否复用：配置与两个输入指纹全中，且发布 ``.ks`` 的哈希对得上。"""
        code = item["code"]
        rel = _species_rel_dir(item["order_dir"], code)
        folder = _require_path(WORK_ROOT, "WORK_ROOT") / rel
        published = _require_path(PUB_KS, "PUB_KS") / rel
        published_ks = published / f"{code}.ks"
        if ks_rows(published_ks) <= 0 or not valid_png(published / f"{code}.kp.png"):
            return False
        scope = self._read_scope(folder / f"{code}.ks.scope.json")
        if not scope:
            return False
        for key, value in self._inputs(code, folder).items():
            if scope.get(key) != value:
                return False
        return scope.get("ks_sha256") == _digest(published_ks)

    def _icl_inputs(self, code: str, folder: Path) -> dict[str, object]:
        """共线性层的输入指纹。不含 collinearity 本身，避免自我引用。"""
        cfg = self.tandem_cfg
        blast = folder / (f"{code}.blast.tf" if cfg.source_clean else f"{code}.blast")
        return {
            "scope_version": SCOPE_VERSION,
            "pipeline_version": version.__version__,
            "source_clean": cfg.source_clean,
            "max_intervening": cfg.max_intervening,
            "block_filter": cfg.block_filter,
            "tandem_length": cfg.tandem_length,
            "blast": _stamp(blast),
        }

    def icl_is_current(self, code: str, folder: Path) -> bool:
        """共线性层能否复用：配置与源头 blast 指纹全中。"""
        target = folder / (
            f"{code}.icl.tf" if self.tandem_cfg.block_filter else f"{code}.icl"
        )
        if not target.is_file() or target.stat().st_size == 0:
            return False
        scope = self._read_scope(folder / f"{code}.icl.scope.json")
        if not scope:
            return False
        return all(
            scope.get(key) == value
            for key, value in self._icl_inputs(code, folder).items()
        )

    def ensure_icl(self, code: str, folder: Path, conf: Path) -> Path:
        """把共线性算到过滤后的块文件并登记指纹，返回该文件路径。"""
        icl = folder / f"{code}.icl"
        blast_input = folder / (
            f"{code}.blast.tf" if self.tandem_cfg.source_clean else f"{code}.blast"
        )
        # icl 必须比它吃的 blast 新。否则改了 --max-intervening 或换了源头清洗
        # 开关，共线性还是上一份 blast 算的，后面全跟着错。
        stale_icl = collinearity_is_stale(icl, blast_input)
        if self.force or stale_icl or not icl.is_file() or icl.stat().st_size == 0:
            if stale_icl and not self.force:
                log(f"{code} 共线性比 blast 旧，重算 -icl")
            legacy_icl = (
                LEGACY_WORK / f"{code}_base" / code / f"{code}.icl"
                if LEGACY_WORK is not None
                else None
            )
            if (
                not self.force
                and not self.tandem_cfg.source_clean  # 源头清洗改变了 blast，旧 icl 不可复用
                and legacy_icl is not None
                and legacy_icl.is_file()
                and legacy_icl.stat().st_size > 0
                and legacy_icl.stat().st_mtime >= (folder / f"{code}.blast").stat().st_mtime
            ):
                if icl.is_file():
                    icl.unlink()
                try:
                    os.link(legacy_icl, icl)
                except OSError:
                    shutil.copy2(legacy_icl, icl)
            else:
                # 先写 .part 再改名：中途被杀不会留下看着能用的半截 icl。
                part = folder / f"{code}.icl.part"
                if part.is_file():
                    part.unlink()
                rc = self.wgdi("-icl", conf, folder, folder / "wgdi_icl.log")
                if rc != 0 or not part.is_file() or part.stat().st_size == 0:
                    raise RuntimeError(f"wgdi -icl 失败 rc={rc}")
                os.replace(part, icl)
        # 区块层提前落点：串联块在进 Ks 之前就整块删掉，不为它们跑 YN00。
        blocks_path = icl
        if self.tandem_cfg.block_filter:
            total, removed, kept = self.filter_icl(code, folder)
            log(f"{code} 区块层串联清洗（icl）：剔除 {removed}/{total} 块，保留 {kept} 块")
            blocks_path = folder / f"{code}.icl.tf"
        self._write_scope(
            folder / f"{code}.icl.scope.json", self._icl_inputs(code, folder)
        )
        return blocks_path

    def write_raw_icl_config(self, code: str, folder: Path) -> Path:
        """完全原始共线性的专用配置：吃未清洗 blast，两层串联重复都保留。

        单独一份 conf，不碰 ``wgdi.conf``——后者正被 Ks 链路逐步读取，改它会让
        同一物种的两条链路串配置。
        """
        conf = folder / "wgdi_raw_icl.conf"
        conf.write_text(
            f"""[collinearity]
blast = {code}.blast
gff1 = {code}.new.gff
gff2 = {code}.new.gff
lens1 = {code}.lens
lens2 = {code}.lens
blast_reverse = false
multiple = 1
process = {self.threads}
evalue = 1e-5
score = 100
grading = 50,25,10
mg = 25,25
pvalue = 1
repeat_number = 10
position = order
savefile = {code}.icl.raw.part
""",
            encoding="utf-8",
            newline="\n",
        )
        return conf

    def ensure_icl_raw(self, code: str, folder: Path) -> Path:
        """产出 ``{code}.icl.raw``：源头层与区块层都不过滤的原始共线性。"""
        target = folder / f"{code}.icl.raw"
        blast = folder / f"{code}.blast"
        if (
            not self.force
            and target.is_file()
            and target.stat().st_size > 0
            and not collinearity_is_stale(target, blast)
        ):
            return target
        conf = self.write_raw_icl_config(code, folder)
        part = folder / f"{code}.icl.raw.part"
        if part.is_file():
            part.unlink()
        rc = self.wgdi("-icl", conf, folder, folder / "wgdi_icl_raw.log")
        if rc != 0 or not part.is_file() or part.stat().st_size == 0:
            raise RuntimeError(f"wgdi -icl（原始）失败 rc={rc}")
        os.replace(part, target)
        return target

    def publish_icl(self, item: dict[str, str], folder: Path) -> None:
        """把原始共线性与清洗后共线性一起放进物种交付目录。

        两份都要留：``.icl.raw`` 两层串联重复全保留，``.icl.tf`` 两层都剔除，
        Ks 只吃后者。只留在工作目录不行——那是临时区，会被清理。中间态
        ``.icl``（源头已洗、区块未洗）不发布，避免被误当成可用结果。
        """
        code = item["code"]
        target = _require_path(PUB_KS, "PUB_KS") / _species_rel_dir(item["order_dir"], code)
        target.mkdir(parents=True, exist_ok=True)
        names = [f"{code}.icl.raw"]
        if self.tandem_cfg.block_filter:
            names.append(f"{code}.icl.tf")
        for name in names:
            source = folder / name
            if source.is_file() and source.stat().st_size > 0:
                shutil.copy2(source, target / name)

    def icl_raw(self, item: dict[str, str]) -> None:
        """只产出完全原始的共线性，供对照清洗效果；不参与 Ks。"""
        code = item["code"]
        started = time.time()
        try:
            folder, _conf = self.prepare(item)
            self.ensure_blast(code, folder)
            target = self.ensure_icl_raw(code, folder)
            self.publish_icl(item, folder)
            total = len(read_icl_blocks(target))
            record({
                "code": code, "order_dir": item["order_dir"], "stage": "icl-raw",
                "status": "ok", "seconds": round(time.time() - started, 1),
                "detail": f"blocks={total}",
            })
            log(f"{code} icl-raw OK blocks={total} ({time.time() - started:.0f}s)")
        except Exception as exc:  # noqa: BLE001 - 单物种失败不拖垮整批
            detail = str(exc)[:300]
            self._record_failure(code, "icl-raw", detail)
            record({
                "code": code, "order_dir": item["order_dir"], "stage": "icl-raw",
                "status": "fail", "seconds": round(time.time() - started, 1),
                "detail": detail,
            })
            log(f"{code} icl-raw FAIL: {exc}")

    def icl(self, item: dict[str, str]) -> None:
        """只算到过滤后的共线性，不碰 Ks——先确认块集合干净，再决定跑不跑 Ks。"""
        code = item["code"]
        folder = _require_path(WORK_ROOT, "WORK_ROOT") / _species_rel_dir(item["order_dir"], code)
        if not self.force and self.icl_is_current(code, folder):
            self.publish_icl(item, folder)
            return
        started = time.time()
        try:
            folder, conf = self.prepare(item)
            self.ensure_blast(code, folder)
            if self.tandem_cfg.source_clean:
                kept, removed = self.filter_tandem_pairs(code, folder)
                log(f"{code} 源头串联清洗：剔除 {removed} 同源对，保留 {kept}")
            blocks_path = self.ensure_icl(code, folder, conf)
            self.ensure_icl_raw(code, folder)
            self.publish_icl(item, folder)
            total = len(read_icl_blocks(blocks_path))
            record({
                "code": code, "order_dir": item["order_dir"], "stage": "icl",
                "status": "ok", "seconds": round(time.time() - started, 1),
                "detail": f"blocks={total}",
            })
            log(f"{code} icl OK blocks={total} ({time.time() - started:.0f}s)")
        except Exception as exc:  # noqa: BLE001 - 单物种失败不拖垮整批
            detail = str(exc)[:300]
            self._record_failure(code, "icl", detail)
            record({
                "code": code, "order_dir": item["order_dir"], "stage": "icl",
                "status": "fail", "seconds": round(time.time() - started, 1),
                "detail": detail,
            })
            log(f"{code} icl FAIL: {exc}")

    # -- 阶段 ------------------------------------------------------------- #

    def dotplot(self, item: dict[str, str]) -> None:
        code = item["code"]
        rel = _species_rel_dir(item["order_dir"], code)
        published = _require_path(PUB_DOT, "PUB_DOT") / rel / f"{code}.png"
        folder = _require_path(WORK_ROOT, "WORK_ROOT") / rel
        # 出版目录里已有合格点图、且指纹与本轮输入一致才算完成。只判“文件在
        # 不在”会让旧 blast 画出来的图永远不被替换。
        if not self.force and self.dotplot_is_current(item):
            return
        started = time.time()
        try:
            folder, conf = self.prepare(item)
            self.ensure_blast(code, folder)
            if self.tandem_cfg.source_clean:
                kept, removed = self.filter_tandem_pairs(code, folder)
                log(f"{code} 源头串联清洗：剔除 {removed} 同源对，保留 {kept}")
            target = folder / f"{code}.png"
            # 进到这里说明发布图与当前输入对不上，必须重画。工作目录那张是上一份
            # blast 画的；只判“文件在不在”会把它再发布一次，然后写一份自称匹配
            # 当前输入的 scope——指纹就成了摆设。
            if target.is_file():
                target.unlink()
            rc = self.wgdi("-d", conf, folder, folder / "wgdi_dotplot.log")
            if rc != 0 or not valid_png(target):
                raise RuntimeError(f"wgdi -d 失败 rc={rc}")
            published.parent.mkdir(parents=True, exist_ok=True)
            shutil.copy2(target, published)
            self._write_scope(
                folder / f"{code}.dotplot.scope.json",
                {**self._inputs(code, folder), "png_sha256": _digest(published)},
            )
            (folder / ".dotplot.done").write_text(
                time.strftime("%Y-%m-%d %H:%M:%S"), encoding="utf-8"
            )
            record({
                "code": code, "order_dir": item["order_dir"], "stage": "dotplot",
                "status": "ok", "seconds": round(time.time() - started, 1), "detail": "",
            })
            log(f"{code} dotplot OK ({time.time() - started:.0f}s)")
        except Exception as exc:  # noqa: BLE001 - 单物种失败不拖垮整批
            detail = str(exc)[:300]
            self._record_failure(code, "dotplot", detail)
            record({
                "code": code, "order_dir": item["order_dir"], "stage": "dotplot",
                "status": "fail", "seconds": round(time.time() - started, 1),
                "detail": detail,
            })
            log(f"{code} dotplot FAIL: {exc}")

    def ks(self, item: dict[str, str]) -> None:
        code = item["code"]
        rel = _species_rel_dir(item["order_dir"], code)
        folder = _require_path(WORK_ROOT, "WORK_ROOT") / rel
        published = _require_path(PUB_KS, "PUB_KS") / rel
        marker = folder / ".ks.done"
        # 以出版目录的产物 + 输入指纹为准；标记只是本地记录，不能当唯一判据。
        if not self.force and self.ks_is_current(item):
            self.publish_icl(item, folder)
            return
        started = time.time()
        try:
            folder, conf = self.prepare(item)
            self.ensure_blast(code, folder)
            if self.tandem_cfg.source_clean:
                kept, removed = self.filter_tandem_pairs(code, folder)
                log(f"{code} 源头串联清洗：剔除 {removed} 同源对，保留 {kept}")
            blocks_path = self.ensure_icl(code, folder, conf)
            self.ensure_icl_raw(code, folder)
            self.publish_icl(item, folder)
            blocks = read_icl_blocks(blocks_path)
            total_pairs = sum(len(block) - 1 for block in blocks)
            if total_pairs <= 0:
                raise RuntimeError("共线性结果里没有基因对")
            # 上次被杀在画图阶段时 .ks 已经算完，不必重算几万个基因对。复用条件是
            # 这份 .ks 确实由当前的共线性文件算出来的、且行数与记录相符——单看文件
            # 存在会吃掉旧口径，单看“有行”会吃掉半截文件。
            merged_scope_path = folder / f"{code}.ks.merged.json"
            existing_rows = merged_rows_if_current(
                folder, code, blocks_path, self.force
            )
            merged = existing_rows or self.run_ks_shards(code, folder, blocks, total_pairs)
            self._write_scope(
                merged_scope_path,
                {"collinearity": _stamp(blocks_path), "merged_rows": merged},
            )
            if merged == 0:
                raise RuntimeError("Ks 合并后没有有效行")
            rc = self.wgdi("-bi", conf, folder, folder / "wgdi_ks_figs.log")
            blockinfo = folder / f"{code}.bi.csv"
            if rc != 0 or not (blockinfo.is_file() and blockinfo.stat().st_size > 0):
                raise RuntimeError(f"wgdi -bi 失败 rc={rc}")
            kept, removed = self.filter_tandem(code, folder)
            if self.tandem_cfg.block_filter:
                log(f"{code} 区块层复核（blockinfo）：剔除 {removed}/{kept + removed} 块，保留 {kept} 块")
            # 三个吃 tandem 的阶段：显式带 --remove-tandem，不依赖配置文件是否写全。
            tandem_args = ["--remove-tandem"] if self.tandem_cfg.block_filter else []
            for stage, suffix, check, extra in (
                ("-c", f"{code}.bi.c.csv", lambda p: p.is_file() and p.stat().st_size > 0, tandem_args),
                ("-bk", f"{code}.bk.png", valid_png, tandem_args),
                ("-kp", f"{code}.kp.png", valid_png, tandem_args),
                ("-pf", f"{code}.pf.png", valid_png, []),
            ):
                rc = self.wgdi(stage, conf, folder, folder / "wgdi_ks_figs.log", extra)
                target = folder / suffix
                if rc != 0 or not check(target):
                    raise RuntimeError(f"wgdi {stage} 失败 rc={rc}")
            summary = folder / f"{code}.ks_summary.tsv"
            write_ks_summary(folder / f"{code}.ks", summary)
            published.mkdir(parents=True, exist_ok=True)
            for name in (
                f"{code}.ks", f"{code}.bi.csv", f"{code}.bi.c.csv", f"{code}.bi.tf.csv",
                f"{code}.bk.png", f"{code}.kp.png", f"{code}.pf.png", f"{code}.ks_summary.tsv",
            ):
                source = folder / name
                if source.is_file() and source.stat().st_size > 0:
                    shutil.copy2(source, published / name)
            marker.write_text(time.strftime("%Y-%m-%d %H:%M:%S"), encoding="utf-8")
            self._write_scope(
                folder / f"{code}.ks.scope.json",
                {**self._inputs(code, folder), "ks_sha256": _digest(published / f"{code}.ks")},
            )
            record({
                "code": code, "order_dir": item["order_dir"], "stage": "ks",
                "status": "ok", "seconds": round(time.time() - started, 1),
                "detail": f"pairs={merged}",
            })
            log(f"{code} ks OK pairs={merged} ({time.time() - started:.0f}s)")
        except Exception as exc:  # noqa: BLE001
            detail = str(exc)[:300]
            self._record_failure(code, "ks", detail)
            record({
                "code": code, "order_dir": item["order_dir"], "stage": "ks",
                "status": "fail", "seconds": round(time.time() - started, 1),
                "detail": detail,
            })
            log(f"{code} ks FAIL: {exc}")

    # -- 种间比较（A vs B，无串联清洗） ----------------------------------- #

    def write_pair_config(
        self,
        item_a: dict[str, str],
        item_b: dict[str, str],
        folder: Path,
    ) -> Path:
        code_a = item_a["code"]
        code_b = item_b["code"]
        prefix = f"{code_a}_vs_{code_b}"
        label_a = plot_labels.abbreviate(item_a["latin"]) or code_a
        label_b = plot_labels.abbreviate(item_b["latin"]) or code_b
        conf = folder / "wgdi.conf"
        conf.write_text(
            f"""[dotplot]
blast = {prefix}.blast
gff1 = {code_a}.new.gff
gff2 = {code_b}.new.gff
lens1 = {code_a}.lens
lens2 = {code_b}.lens
genome1_name = {label_a}
genome2_name = {label_b}
multiple = 1
score = 100
evalue = 1e-5
repeat_number = 10
position = order
blast_reverse = false
ancestor_left = none
ancestor_top = none
markersize = 0.5
figsize = 10,10
savefig = {prefix}.png

[collinearity]
blast = {prefix}.blast
gff1 = {code_a}.new.gff
gff2 = {code_b}.new.gff
lens1 = {code_a}.lens
lens2 = {code_b}.lens
blast_reverse = false
multiple = 1
process = {self.threads}
evalue = 1e-5
score = 100
grading = 50,25,10
mg = 25,25
pvalue = 1
repeat_number = 10
position = order
savefile = {prefix}.icl.part

[ks]
cds_file = {prefix}.cds
pep_file = {prefix}.pep
align_software = muscle
pairs_file = {prefix}.icl
ks_file = {prefix}.ks

[blockinfo]
blast = {prefix}.blast
gff1 = {code_a}.new.gff
gff2 = {code_b}.new.gff
lens1 = {code_a}.lens
lens2 = {code_b}.lens
collinearity = {prefix}.icl
score = 100
evalue = 1e-5
repeat_number = 20
position = order
ks = {prefix}.ks
ks_col = ks_NG86
savefile = {prefix}.bi.csv

[correspondence]
blockinfo = {prefix}.bi.csv
lens1 = {code_a}.lens
lens2 = {code_b}.lens
tandem = true
tandem_length = {self.tandem_cfg.tandem_length}
pvalue = 0.2
block_length = 5
tandem_ratio = 0.5
multiple = 1
homo = -1,1
savefile = {prefix}.bi.c.csv

[blockks]
lens1 = {code_a}.lens
lens2 = {code_b}.lens
genome1_name = {label_a}
genome2_name = {label_b}
blockinfo = {prefix}.bi.csv
pvalue = 0.2
tandem = true
tandem_length = {self.tandem_cfg.tandem_length}
markersize = 1
area = 0,2
block_length = 5
figsize = 8,8
savefig = {prefix}.bk.png

[kspeaks]
blockinfo = {prefix}.bi.csv
pvalue = 0.2
tandem = true
block_length = 5
ks_area = 0,10
multiple = 1
homo = 0,1
fontsize = 9
area = 0,3
figsize = 10,6.18
savefig = {prefix}.kp.png
savefile = {prefix}.kp

[peaksfit]
blockinfo = {prefix}.bi.csv
mode = median
bins_number = 200
ks_area = 0,10
fontsize = 9
area = 0,3
figsize = 10,6.18
shadow = true
savefig = {prefix}.pf.png
""",
            encoding="utf-8",
            newline="\n",
        )
        return conf

    def prepare_pair(
        self,
        item_a: dict[str, str],
        item_b: dict[str, str],
    ) -> tuple[Path, Path]:
        code_a = item_a["code"]
        code_b = item_b["code"]
        prefix = f"{code_a}_vs_{code_b}"
        folder = _pair_work_dir(prefix)
        self.stage_inputs(Path(item_a["bundle"]), folder, code_a)
        self.stage_inputs(Path(item_b["bundle"]), folder, code_b)
        _concat_fasta_disjoint(
            folder / f"{code_a}.cds",
            folder / f"{code_b}.cds",
            folder / f"{prefix}.cds",
            code_a,
            code_b,
        )
        _concat_fasta_disjoint(
            folder / f"{code_a}.pep",
            folder / f"{code_b}.pep",
            folder / f"{prefix}.pep",
            code_a,
            code_b,
        )
        conf = self.write_pair_config(item_a, item_b, folder)
        return folder, conf

    def ensure_pair_blast(
        self,
        code_a: str,
        code_b: str,
        prefix: str,
        folder: Path,
    ) -> None:
        pep_a = folder / f"{code_a}.pep"
        pep_b = folder / f"{code_b}.pep"
        db = folder / f"{code_b}.dmnd"
        blast = folder / f"{prefix}.blast"
        latest_pep_mtime = max(pep_a.stat().st_mtime, pep_b.stat().st_mtime)
        if blast.is_file() and blast.stat().st_size > 0 and blast.stat().st_mtime >= latest_pep_mtime:
            return
        log_path = folder / "diamond.log"
        diamond_bin = DIAMOND or _resolve_diamond()
        if not db.is_file() or db.stat().st_mtime < pep_b.stat().st_mtime:
            rc = self.run(
                [diamond_bin, "makedb", "--in", pep_b.name, "--db", code_b, "--threads", self.threads],
                folder,
                log_path,
            )
            if rc != 0:
                raise RuntimeError(f"diamond makedb 失败 rc={rc}")
        part = folder / f"{prefix}.blast.part"
        rc = self.run(
            [
                diamond_bin, "blastp",
                "--query", pep_a.name,
                "--db", code_b,
                "--out", part.name,
                "--outfmt", "6", "qseqid", "sseqid", "pident", "length", "mismatch",
                "gapopen", "qstart", "qend", "sstart", "send", "evalue", "bitscore",
                "--evalue", "1e-5",
                "--max-target-seqs", "20",
                "--threads", self.threads,
                "--block-size", "4",
                "--comp-based-stats", "0",
                "--very-sensitive",
            ],
            folder,
            log_path,
        )
        if rc != 0 or not part.is_file() or part.stat().st_size == 0:
            raise RuntimeError(f"diamond blastp 失败 rc={rc}")
        os.replace(part, blast)

    def _pair_inputs(self, prefix: str, folder: Path) -> dict[str, object]:
        return {
            "scope_version": SCOPE_VERSION,
            "pipeline_version": version.__version__,
            "mode": "inter_species",
            "blast": _stamp(folder / f"{prefix}.blast"),
            "collinearity": _stamp(folder / f"{prefix}.icl"),
        }

    def pair_dotplot_is_current(self, prefix: str, folder: Path, published: Path) -> bool:
        if not valid_png(published):
            return False
        scope = self._read_scope(folder / f"{prefix}.dotplot.scope.json")
        if not scope:
            return False
        payload = self._pair_inputs(prefix, folder)
        for key in ("scope_version", "pipeline_version", "mode", "blast"):
            if scope.get(key) != payload[key]:
                return False
        return scope.get("png_sha256") == _digest(published)

    def pair_icl_is_current(self, prefix: str, folder: Path) -> bool:
        icl = folder / f"{prefix}.icl"
        if not icl.is_file() or icl.stat().st_size == 0:
            return False
        scope = self._read_scope(folder / f"{prefix}.icl.scope.json")
        if not scope:
            return False
        payload = self._pair_inputs(prefix, folder)
        for key in ("scope_version", "pipeline_version", "mode", "blast"):
            if scope.get(key) != payload[key]:
                return False
        return True

    def pair_ks_is_current(self, prefix: str, folder: Path, published: Path) -> bool:
        published_ks = published / f"{prefix}.ks"
        if ks_rows(published_ks) <= 0 or not valid_png(published / f"{prefix}.kp.png"):
            return False
        scope = self._read_scope(folder / f"{prefix}.ks.scope.json")
        if not scope:
            return False
        for key, value in self._pair_inputs(prefix, folder).items():
            if scope.get(key) != value:
                return False
        return scope.get("ks_sha256") == _digest(published_ks)

    def ensure_pair_icl(self, prefix: str, folder: Path, conf: Path) -> Path:
        icl = folder / f"{prefix}.icl"
        blast = folder / f"{prefix}.blast"
        stale_icl = collinearity_is_stale(icl, blast)
        if self.force or stale_icl or not icl.is_file() or icl.stat().st_size == 0:
            part = folder / f"{prefix}.icl.part"
            if part.is_file():
                part.unlink()
            rc = self.wgdi("-icl", conf, folder, folder / "wgdi_icl.log")
            if rc != 0 or not part.is_file() or part.stat().st_size == 0:
                raise RuntimeError(f"wgdi -icl（种间）失败 rc={rc}")
            os.replace(part, icl)
        self._write_scope(
            folder / f"{prefix}.icl.scope.json",
            {
                "scope_version": SCOPE_VERSION,
                "pipeline_version": version.__version__,
                "mode": "inter_species",
                "blast": _stamp(blast),
            },
        )
        return icl

    def publish_pair_icl(self, prefix: str, folder: Path) -> None:
        source = folder / f"{prefix}.icl"
        if source.is_file() and source.stat().st_size > 0:
            target = _pair_pub_dir(prefix)
            target.mkdir(parents=True, exist_ok=True)
            shutil.copy2(source, target / f"{prefix}.icl")

    def pair_dotplot(self, pair: tuple[dict[str, str], dict[str, str]]) -> None:
        item_a, item_b = pair
        code_a, code_b = item_a["code"], item_b["code"]
        prefix = f"{code_a}_vs_{code_b}"
        folder = _pair_work_dir(prefix)
        published = _pair_pub_dir(prefix) / f"{prefix}.png"
        if not self.force and self.pair_dotplot_is_current(prefix, folder, published):
            return
        started = time.time()
        try:
            folder, conf = self.prepare_pair(item_a, item_b)
            self.ensure_pair_blast(code_a, code_b, prefix, folder)
            target = folder / f"{prefix}.png"
            if target.is_file():
                target.unlink()
            rc = self.wgdi("-d", conf, folder, folder / "wgdi_dotplot.log")
            if rc != 0 or not valid_png(target):
                raise RuntimeError(f"wgdi -d（种间）失败 rc={rc}")
            published.parent.mkdir(parents=True, exist_ok=True)
            shutil.copy2(target, published)
            self._write_scope(
                folder / f"{prefix}.dotplot.scope.json",
                {**self._pair_inputs(prefix, folder), "png_sha256": _digest(published)},
            )
            record({
                "code": prefix, "order_dir": "pairs", "stage": "dotplot",
                "status": "ok", "seconds": round(time.time() - started, 1), "detail": "",
            })
            log(f"{prefix} dotplot OK ({time.time() - started:.0f}s)")
        except Exception as exc:  # noqa: BLE001
            detail = str(exc)[:300]
            self._record_failure(prefix, "dotplot", detail)
            record({
                "code": prefix, "order_dir": "pairs", "stage": "dotplot",
                "status": "fail", "seconds": round(time.time() - started, 1),
                "detail": detail,
            })
            log(f"{prefix} dotplot FAIL: {exc}")

    def pair_icl(self, pair: tuple[dict[str, str], dict[str, str]]) -> None:
        item_a, item_b = pair
        code_a, code_b = item_a["code"], item_b["code"]
        prefix = f"{code_a}_vs_{code_b}"
        folder = _pair_work_dir(prefix)
        if not self.force and self.pair_icl_is_current(prefix, folder):
            self.publish_pair_icl(prefix, folder)
            return
        started = time.time()
        try:
            folder, conf = self.prepare_pair(item_a, item_b)
            self.ensure_pair_blast(code_a, code_b, prefix, folder)
            blocks_path = self.ensure_pair_icl(prefix, folder, conf)
            self.publish_pair_icl(prefix, folder)
            total = len(read_icl_blocks(blocks_path))
            record({
                "code": prefix, "order_dir": "pairs", "stage": "icl",
                "status": "ok", "seconds": round(time.time() - started, 1),
                "detail": f"blocks={total}",
            })
            log(f"{prefix} icl OK blocks={total} ({time.time() - started:.0f}s)")
        except Exception as exc:  # noqa: BLE001
            detail = str(exc)[:300]
            self._record_failure(prefix, "icl", detail)
            record({
                "code": prefix, "order_dir": "pairs", "stage": "icl",
                "status": "fail", "seconds": round(time.time() - started, 1),
                "detail": detail,
            })
            log(f"{prefix} icl FAIL: {exc}")

    def pair_ks(self, pair: tuple[dict[str, str], dict[str, str]]) -> None:
        item_a, item_b = pair
        code_a, code_b = item_a["code"], item_b["code"]
        prefix = f"{code_a}_vs_{code_b}"
        folder = _pair_work_dir(prefix)
        published = _pair_pub_dir(prefix)
        if not self.force and self.pair_ks_is_current(prefix, folder, published):
            self.publish_pair_icl(prefix, folder)
            return
        started = time.time()
        try:
            folder, conf = self.prepare_pair(item_a, item_b)
            self.ensure_pair_blast(code_a, code_b, prefix, folder)
            blocks_path = self.ensure_pair_icl(prefix, folder, conf)
            self.publish_pair_icl(prefix, folder)
            blocks = read_icl_blocks(blocks_path)
            total_pairs = sum(len(block) - 1 for block in blocks)
            if total_pairs <= 0:
                raise RuntimeError("种间共线性结果里没有基因对")
            merged_scope_path = folder / f"{prefix}.ks.merged.json"
            existing_rows = merged_rows_if_current(
                folder, prefix, blocks_path, self.force
            )
            merged = existing_rows or self.run_ks_shards(prefix, folder, blocks, total_pairs)
            self._write_scope(
                merged_scope_path,
                {"collinearity": _stamp(blocks_path), "merged_rows": merged},
            )
            if merged == 0:
                raise RuntimeError("Ks 合并后没有有效行")
            rc = self.wgdi("-bi", conf, folder, folder / "wgdi_ks_figs.log")
            blockinfo = folder / f"{prefix}.bi.csv"
            if rc != 0 or not (blockinfo.is_file() and blockinfo.stat().st_size > 0):
                raise RuntimeError(f"wgdi -bi（种间）失败 rc={rc}")
            for stage, suffix, check in (
                ("-c", f"{prefix}.bi.c.csv", lambda p: p.is_file() and p.stat().st_size > 0),
                ("-bk", f"{prefix}.bk.png", valid_png),
                ("-kp", f"{prefix}.kp.png", valid_png),
                ("-pf", f"{prefix}.pf.png", valid_png),
            ):
                rc = self.wgdi(stage, conf, folder, folder / "wgdi_ks_figs.log", [])
                target = folder / suffix
                if rc != 0 or not check(target):
                    raise RuntimeError(f"wgdi {stage}（种间）失败 rc={rc}")
            summary = folder / f"{prefix}.ks_summary.tsv"
            write_ks_summary(folder / f"{prefix}.ks", summary)
            published.mkdir(parents=True, exist_ok=True)
            for name in (
                f"{prefix}.ks", f"{prefix}.bi.csv", f"{prefix}.bi.c.csv",
                f"{prefix}.bk.png", f"{prefix}.kp.png", f"{prefix}.pf.png",
                f"{prefix}.ks_summary.tsv",
            ):
                source = folder / name
                if source.is_file() and source.stat().st_size > 0:
                    shutil.copy2(source, published / name)
            self._write_scope(
                folder / f"{prefix}.ks.scope.json",
                {**self._pair_inputs(prefix, folder), "ks_sha256": _digest(published / f"{prefix}.ks")},
            )
            record({
                "code": prefix, "order_dir": "pairs", "stage": "ks",
                "status": "ok", "seconds": round(time.time() - started, 1),
                "detail": f"pairs={merged}",
            })
            log(f"{prefix} ks OK pairs={merged} ({time.time() - started:.0f}s)")
        except Exception as exc:  # noqa: BLE001
            detail = str(exc)[:300]
            self._record_failure(prefix, "ks", detail)
            record({
                "code": prefix, "order_dir": "pairs", "stage": "ks",
                "status": "fail", "seconds": round(time.time() - started, 1),
                "detail": detail,
            })
            log(f"{prefix} ks FAIL: {exc}")

    def run_ks_shards(self, code: str, folder: Path, blocks: list[list[str]], total_pairs: int) -> int:
        """把共线性块切成若干片并行算 Ks，再合并回一份 ``.ks``。"""

        workers = max(1, min(self.shards, math.ceil(total_pairs / 2000)))
        shards: list[list[list[str]]] = [[] for _ in range(workers)]
        for index, block in enumerate(blocks):
            shards[index % workers].append(block)

        def one(index: int, part: list[list[str]]) -> tuple[int, Path]:
            shard_dir = folder / f"ks_shard_{index + 1}"
            shard_dir.mkdir(parents=True, exist_ok=True)
            reset_shard_outputs(shard_dir, code)
            for suffix in (".cds", ".pep"):
                source = folder / f"{code}{suffix}"
                target = shard_dir / f"{code}{suffix}"
                if not target.is_file():
                    try:
                        os.link(source, target)
                    except OSError:
                        shutil.copy2(source, target)
            with (shard_dir / f"{code}.icl").open("w", encoding="utf-8", newline="\n") as handle:
                for block in part:
                    handle.writelines(block)
            conf = shard_dir / "ks.conf"
            conf.write_text(
                "[ks]\n"
                f"cds_file = {code}.cds\n"
                f"pep_file = {code}.pep\n"
                "align_software = muscle\n"
                f"pairs_file = {code}.icl\n"
                f"ks_file = {code}.ks\n",
                encoding="utf-8",
                newline="\n",
            )
            rc = self.wgdi("-ks", conf, shard_dir, shard_dir / "ks.log")
            return rc, shard_dir / f"{code}.ks"

        results: list[tuple[int, Path]] = []
        with ThreadPoolExecutor(max_workers=workers) as pool:
            futures = [
                pool.submit(one, index, part)
                for index, part in enumerate(shards)
                if part
            ]
            for future in as_completed(futures):
                results.append(future.result())
        return merge_ks(code, results, folder / f"{code}.ks")


# --------------------------------------------------------------------------- #
# 共线性块与 Ks 表处理
# --------------------------------------------------------------------------- #


def read_icl_blocks(path: Path) -> list[list[str]]:
    blocks: list[list[str]] = []
    current: list[str] | None = None
    with path.open(encoding="utf-8", errors="replace") as handle:
        for line in handle:
            if line.startswith("# Alignment"):
                current = [line]
                blocks.append(current)
            elif current is not None and line.strip():
                current.append(line)
    return blocks


def reset_shard_outputs(shard_dir: Path, code: str) -> None:
    """清掉分片目录里上一轮的 ``.ks``，别的文件（cds/pep 硬链接）不动。

    WGDI 的 ``ks.py`` 遇到已存在的 ``.ks`` 会先读进来、把里面的对从待算列表
    剔除、再以 ``a+`` 追加（见 wgdi/ks.py 的 ``os.path.exists`` 分支）。分片数
    或块集合一变，残留文件就让新一批对根本算不出来，结果静默变成上一轮的数字。
    """
    stale = shard_dir / f"{code}.ks"
    if stale.is_file():
        stale.unlink()


def collinearity_is_stale(icl: Path, blast: Path) -> bool:
    """``.icl`` 是不是比它吃的 blast 旧。

    判“文件在不在”不够：改了 ``--max-intervening`` 或翻源头清洗开关，blast 变新、
    icl 还是上一份算的，后面 Ks 全跟着错。
    """
    try:
        return (
            icl.is_file()
            and blast.is_file()
            and icl.stat().st_mtime < blast.stat().st_mtime
        )
    except OSError:
        return False


def merged_rows_if_current(
    folder: Path, code: str, blocks_path: Path, force: bool
) -> int:
    """上次合并的 ``.ks`` 能否直接复用；不满足条件返回 0，调用方据此重算。

    三条同时成立才算数：共线性指纹与当前一致、文件里有行、行数与上次记录相符。
    最后一条是补的——合并途中被杀会留下半截 ``.ks``，只看“有没有行”就会拿它去
    跑 ``-bi``，少算的基因对不会报错。
    """
    if force:
        return 0
    try:
        scope = json.loads(
            (folder / f"{code}.ks.merged.json").read_text(encoding="utf-8")
        )
    except (OSError, ValueError):
        return 0
    if scope.get("collinearity") != _stamp(blocks_path):
        return 0
    present = ks_rows(folder / f"{code}.ks")
    if present and present == scope.get("merged_rows"):
        return present
    return 0


def merge_ks(code: str, results: list[tuple[int, Path]], target: Path) -> int:
    seen: set[tuple[str, str]] = set()
    rows: list[list[str]] = []
    for rc, path in results:
        if rc != 0 or not path.is_file():
            continue
        with path.open(encoding="utf-8", errors="replace") as handle:
            header = handle.readline()
            if "id1" not in header:
                continue
            for line in handle:
                parts = line.rstrip("\n").split("\t")
                if len(parts) < 2:
                    continue
                key = (parts[0], parts[1])
                if key in seen:
                    continue
                # 有意保留 (a,b) 与 (b,a) 两个方向：自比对中两方向的比对/YN00
                # 结果可能有微小差异，blockinfo 按块方向取对应行。旧链按首次
                # 出现任意丢弃一个方向（顺序依赖、不可复现），此处不做无序去重。
                seen.add(key)
                rows.append(parts)
    rows.sort(key=lambda items: (items[0], items[1]))
    # 先写 .part 再改名：合并途中被杀，目标文件保持上一份完整内容，不会留下
    # 看着有行、实际只写了一半的 .ks 被下一轮当成结果。
    part = target.with_name(target.name + ".part")
    with part.open("w", encoding="utf-8", newline="\n") as handle:
        handle.write("id1\tid2\tka_NG86\tks_NG86\tka_YN00\tks_YN00\n")
        for row in rows:
            handle.write("\t".join(row[:6]) + "\n")
    os.replace(part, target)
    return len(rows)


def write_ks_summary(ks_path: Path, destination: Path) -> None:
    values: list[float] = []
    with ks_path.open(encoding="utf-8", errors="replace") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            try:
                value = float(row["ks_NG86"])
            except (KeyError, TypeError, ValueError):
                continue
            if math.isfinite(value) and value >= 0:
                values.append(value)
    values.sort()
    with destination.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t")
        writer.writerow(["metric", "value"])
        writer.writerow(["pairs_total", len(values)])
        if not values:
            return

        def quantile(q: float) -> float:
            position = q * (len(values) - 1)
            low = int(math.floor(position))
            high = int(math.ceil(position))
            if low == high:
                return values[low]
            return values[low] + (values[high] - values[low]) * (position - low)

        writer.writerow(["ks_median", round(quantile(0.5), 4)])
        writer.writerow(["ks_q25", round(quantile(0.25), 4)])
        writer.writerow(["ks_q75", round(quantile(0.75), 4)])
        writer.writerow(["ks_max", round(values[-1], 4)])
        bins: dict[float, int] = {}
        for value in values:
            if value < 5:
                key = round(math.floor(value / 0.05) * 0.05, 2)
                bins[key] = bins.get(key, 0) + 1
        if bins:
            peak = max(bins.items(), key=lambda item: item[1])
            writer.writerow(["ks_peak_bin", peak[0]])
            writer.writerow(["ks_peak_count", peak[1]])


# --------------------------------------------------------------------------- #
# 种间配对解析与序列合并
# --------------------------------------------------------------------------- #


def _concat_fasta_disjoint(
    first: Path,
    second: Path,
    destination: Path,
    label_a: str,
    label_b: str,
) -> None:
    """合并两个物种的 FASTA；若出现重名基因 ID 立刻失败关闭，避免 WGDI -ks 静默丢对。"""
    latest = max(first.stat().st_mtime, second.stat().st_mtime)
    if destination.is_file() and destination.stat().st_size > 0 and destination.stat().st_mtime >= latest:
        return
    part = destination.with_name(destination.name + ".part")
    ids_a: set[str] = set()
    collisions: list[str] = []
    with part.open("w", encoding="utf-8", newline="\n") as out:
        with first.open(encoding="utf-8", errors="replace") as handle:
            for line in handle:
                if line.startswith(">"):
                    seq_id = line[1:].strip().split(None, 1)[0]
                    if seq_id:
                        ids_a.add(seq_id)
                out.write(line)
        with second.open(encoding="utf-8", errors="replace") as handle:
            for line in handle:
                if line.startswith(">"):
                    seq_id = line[1:].strip().split(None, 1)[0]
                    if seq_id in ids_a and len(collisions) < 5:
                        collisions.append(seq_id)
                out.write(line)
    if collisions:
        part.unlink(missing_ok=True)
        raise RuntimeError(
            f"种间合并失败：{label_a} 与 {label_b} 存在重名序列 ID（例如 {', '.join(collisions)}）；"
            "请先通过预处理重新生成跨物种唯一基因 ID。"
        )
    os.replace(part, destination)


def parse_pairs_file(path: Path) -> list[str]:
    """读取人工选择的物种对文件（TSV，支持带表头或两列 A\\tB）。"""
    if not path.is_file():
        raise SystemExit(f"物种对文件不存在：{path}")
    raw_lines = [
        line.strip()
        for line in path.read_text(encoding="utf-8-sig", errors="replace").splitlines()
        if line.strip() and not line.strip().startswith("#")
    ]
    if not raw_lines:
        return []
    first_cells = [c.strip().casefold() for c in raw_lines[0].split("\t")]
    specs: list[str] = []
    header_pairs = (
        ("code1", "code2"),
        ("species1", "species2"),
        ("a", "b"),
    )
    start_idx = 0
    col_a, col_b = 0, 1
    for left_key, right_key in header_pairs:
        if left_key in first_cells and right_key in first_cells:
            col_a = first_cells.index(left_key)
            col_b = first_cells.index(right_key)
            start_idx = 1
            break
    for line in raw_lines[start_idx:]:
        cells = line.split("\t") if "\t" in line else line.split()
        if len(cells) <= max(col_a, col_b):
            raise SystemExit(f"物种对文件格式错误（需要两列）：{line!r}")
        specs.append(f"{cells[col_a].strip()}:{cells[col_b].strip()}")
    return specs


def resolve_pairs(
    species: list[dict[str, str]],
    pair_specs: list[str],
    pairs_file: Path | None = None,
) -> list[tuple[dict[str, str], dict[str, str]]]:
    """解析人工显式指定的物种对 A:B；不自动展开全组合。"""
    combined_specs = list(pair_specs)
    if pairs_file is not None:
        combined_specs.extend(parse_pairs_file(pairs_file))
    by_code = {item["code"]: item for item in species}
    resolved: list[tuple[dict[str, str], dict[str, str]]] = []
    seen: set[tuple[str, str]] = set()
    for spec in combined_specs:
        if ":" not in spec:
            raise SystemExit(f"物种对格式无效（应为 A:B）：{spec!r}")
        left_raw, right_raw = spec.split(":", 1)
        left, right = left_raw.strip(), right_raw.strip()
        if not left or not right:
            raise SystemExit(f"物种对格式无效（应为 A:B）：{spec!r}")
        if left == right:
            raise SystemExit(f"种间对比的两个物种不能相同（{left}:{right}）；自比对请不要传 --pair。")
        if left not in by_code or right not in by_code:
            available = ",".join(sorted(by_code))
            raise SystemExit(f"找不到物种缩写（{spec}）；可用物种：{available}")
        key = (left, right)
        if key not in seen:
            seen.add(key)
            resolved.append((by_code[left], by_code[right]))
    return resolved


# --------------------------------------------------------------------------- #
# 入口
# --------------------------------------------------------------------------- #


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(
        description="WGDI 批处理：种内自比对（默认全量）与人工选定种间对比（A:B）",
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    parser.add_argument(
        "--stage", choices=["dotplot", "icl", "icl-raw", "ks", "all"], default="all"
    )
    parser.add_argument("--workers", type=int, default=4, help="同时处理几个物种/物种对")
    parser.add_argument("--threads", type=int, default=4, help="DIAMOND / 共线性线程数")
    parser.add_argument("--shards", type=int, default=4, help="每次比较的 Ks 分片数")
    parser.add_argument("--timeout", type=int, default=7200, help="单条命令超时（秒）")
    parser.add_argument("--codes", default="", help="只跑指定缩写，逗号分隔")
    parser.add_argument("--orders", default="", help="只跑指定目目录，逗号分隔")
    parser.add_argument("--limit", type=int, default=0, help="只跑前 N 个（试跑用）")
    parser.add_argument("--force", action="store_true", help="忽略已有产物，重做")
    parser.add_argument(
        "--include-scaffolds",
        action="store_true",
        help="连 scaffold/contig 级物种一起跑（仅在实验树内默认排除）",
    )
    parser.add_argument(
        "--exclude-list",
        type=Path,
        default=None,
        help="显式指定排除清单 TSV（默认仅实验树内自动启用内置清单）",
    )
    parser.add_argument("--dry-run", action="store_true", help="只列出将处理的物种或物种对")
    parser.add_argument("--data-root", type=Path, default=None,
                        help="显式数据目录（数据根、目目录或单物种 bundle）；默认 <实验根>/02_processed_data")
    parser.add_argument("--lab-root", type=Path, default=None,
                        help="显式实验根（含 01_data/02_processed_data/04_wgdi/06_reports）；默认向上自动探测")
    parser.add_argument("--output-dir", type=Path, default=None,
                        help="独立输出目录（无需实验根结构，与 --lab-root 互斥）")
    parser.add_argument("--work-dir", type=Path, default=None,
                        help="独立工作目录（仅配合 --output-dir 使用；默认 <output-dir>/_work）")
    parser.add_argument("--manifest", type=Path, default=None,
                        help="按 scan 产出的选择清单 TSV 跑（与 --data-root/--codes/--orders 互斥）")
    parser.add_argument(
        "--pair",
        action="append",
        default=[],
        help="人工指定种间两两对比（格式 A:B，可重复；不传则默认对全部物种跑自比对）",
    )
    parser.add_argument(
        "--pairs-file",
        type=Path,
        default=None,
        help="人工选择的种间对比清单 TSV（两列 CODE1\\tCODE2，可选表头 code1/code2）",
    )
    parser.add_argument("--keep-tandem", action="store_true",
                        help="保留串联重复区块（关闭区块层过滤与 WGDI 内部删除）")
    parser.add_argument("--no-source-clean", action="store_true",
                        help="关闭源头级串联/近端同源对清洗")
    parser.add_argument("--min-block", type=int, default=0,
                        help="块内基因对数下限，小于它的短块一并剔除；0=不按长度过滤")
    parser.add_argument("--max-intervening", type=int, default=0,
                        help="源头清洗相邻判据宽度：0=严格相邻（默认），10=含近端重复")
    parser.add_argument("--tandem-length", type=int, default=tandem.DEFAULT_TANDEM_LENGTH,
                        help="区块层串联容差（基因序单位），默认 200")
    args = parser.parse_args(argv)

    if args.lab_root and args.output_dir:
        parser.error("--lab-root 与 --output-dir 互斥")
    if args.manifest and (args.data_root or args.codes or args.orders):
        parser.error("--manifest 与 --data-root/--codes/--orders 互斥")
    inter_species = bool(args.pair or args.pairs_file)
    if inter_species and args.stage == "icl-raw":
        parser.error("种间对比不支持 --stage icl-raw（种间对比无串联重复清洗口径差异）")

    if args.output_dir:
        _configure_standalone_roots(args.output_dir, args.work_dir)
    elif args.lab_root:
        _configure_roots(args.lab_root.resolve())
    elif LAB is None:
        # 包不在实验树内（如 skill 安装位置）：退而从当前工作目录向上探测。
        try:
            _configure_roots(_find_lab_root(Path.cwd()))
        except SystemExit:
            # dry-run 只列物种/物种对，不需要输出目录或实验根；其余用法必须能定位。
            if not (args.dry_run and (args.manifest or args.data_root)):
                parser.error(
                    "无法自动探测实验根（需同级存在 01_data 与 02_processed_data）；"
                    "请用 --output-dir 指定输出目录（通用模式）或用 --lab-root 指定实验根"
                )

    if args.manifest:
        species = load_manifest(args.manifest)
    else:
        resolved_data = args.data_root.resolve() if args.data_root else DATA_ROOT
        if resolved_data is None:
            parser.error("未找到数据目录，请用 --data-root 或 --manifest 显式指定。")
        species = discover_species(resolved_data)
        if args.include_scaffolds:
            scaffold_list: Path | None = None
        elif args.exclude_list is not None:
            scaffold_list = args.exclude_list.resolve()
        elif _is_inside_lab_tree(resolved_data):
            scaffold_list = DEFAULT_SCAFFOLD_EXCLUDED
        else:
            scaffold_list = None
        species = apply_filters(
            species,
            args.codes,
            args.orders,
            args.limit,
            args.include_scaffolds,
            scaffold_list=scaffold_list,
        )
    if not species:
        log("没有匹配到任何物种")
        return 2

    pairs = resolve_pairs(species, args.pair, args.pairs_file) if inter_species else []

    if args.dry_run:
        # 试跑只列物种或物种对，不要求外部工具/解释器就位。
        if inter_species:
            emit(f"发现 {len(pairs)} 组种间对比（dry-run）", to_file=False)
            for item_a, item_b in pairs:
                print(f"{item_a['code']}\t{item_b['code']}\t{item_a['latin']}\t{item_b['latin']}")
        else:
            emit(f"发现 {len(species)} 个物种（dry-run）", to_file=False)
            for item in species:
                print(f"{item['order_dir']}\t{item['code']}\t{item['latin']}")
        return 0

    if BATCH is None:
        parser.error(
            "找不到输出或工作目录。请用 --output-dir 指定输出目录，或用 --lab-root 指定实验根。"
        )
    BATCH.mkdir(parents=True, exist_ok=True)
    global DIAMOND, PERL_BIN
    DIAMOND = _resolve_diamond()
    PERL_BIN = _resolve_perl_bin()
    python = resolve_python()
    if inter_species:
        emit(
            f"发现 {len(pairs)} 组种间对比；python={python} "
            f"workers={args.workers} threads={args.threads} shards={args.shards}",
            to_file=True,
        )
    else:
        emit(
            f"发现 {len(species)} 个物种；python={python} "
            f"workers={args.workers} threads={args.threads} shards={args.shards}",
            to_file=True,
        )

    tandem_cfg = TandemConfig(
        block_filter=not args.keep_tandem,
        tandem_length=args.tandem_length,
        min_block=args.min_block,
        source_clean=not args.no_source_clean,
        max_intervening=args.max_intervening,
    )
    runner = Runner(python, args.threads, args.shards, args.timeout, args.force, tandem_cfg)

    if inter_species:
        stages = ["dotplot", "icl", "ks"] if args.stage == "all" else [args.stage]
        pair_handlers = {
            "dotplot": runner.pair_dotplot,
            "icl": runner.pair_icl,
            "ks": runner.pair_ks,
        }
        for stage in stages:
            log(f"pair {stage}: 待处理 {len(pairs)} 组")
            started = time.time()
            with ThreadPoolExecutor(max_workers=args.workers) as pool:
                futures = [pool.submit(pair_handlers[stage], pair) for pair in pairs]
                for future in as_completed(futures):
                    future.result()
            log(f"pair {stage} 结束，用时 {(time.time() - started) / 60:.1f} 分钟")
    else:
        stages = ["dotplot", "icl", "icl-raw", "ks"] if args.stage == "all" else [args.stage]
        handlers = {
            "dotplot": runner.dotplot,
            "icl": runner.icl,
            "icl-raw": runner.icl_raw,
            "ks": runner.ks,
        }
        for stage in stages:
            todo = species
            log(f"{stage}: 待处理 {len(todo)} 个")
            started = time.time()
            with ThreadPoolExecutor(max_workers=args.workers) as pool:
                futures = [pool.submit(handlers[stage], item) for item in todo]
                for future in as_completed(futures):
                    future.result()
            log(f"{stage} 结束，用时 {(time.time() - started) / 60:.1f} 分钟")

    # 汇总本次运行与历史累计失败，本次有失败则返回非零退出码。
    failed_total = 0
    status_path = _require_path(STATUS_PATH, "STATUS_PATH")
    if status_path.is_file():
        with status_path.open(encoding="utf-8") as handle:
            for row in csv.DictReader(handle, delimiter="\t"):
                if row.get("status") == "fail":
                    failed_total += 1
    log(
        f"状态表：{status_path}（本次失败 {len(runner.failures)} 条，"
        f"历史累计失败记录 {failed_total} 条）"
    )
    return 1 if runner.failures else 0


if __name__ == "__main__":
    sys.exit(main())
