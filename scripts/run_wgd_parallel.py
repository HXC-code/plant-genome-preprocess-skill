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
    ks        ``wgdi -icl`` → 分片 ``wgdi -ks`` → 合并 → ``wgdi -bi`` / ``-kp`` / ``-pf``

用法::

    python run_wgd_parallel.py --stage all --workers 4 --threads 4
    python run_wgd_parallel.py --stage ks --codes Ako,Aai
    python run_wgd_parallel.py --stage dotplot --limit 3 --force
"""

from __future__ import annotations

import argparse
import csv
import math
import os
import shutil
import subprocess
import sys
import threading
import time
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path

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


SCRIPT_DIR = Path(__file__).resolve().parent
PIPELINE = SCRIPT_DIR.parent
LAB = _find_lab_root(SCRIPT_DIR)

DATA_ROOT = LAB / "02_processed_data"
#: 统一交付树：点图与 Ks 成品都发布到 04_wgdi/<中文目>_<拉丁目>/<缩写>/，
#: 与批量驱动 run_wgdi_batch_20261207.ps1 的落盘位置一致。
#: （历史写法曾分到 04_wgdi_dotplots / 05_wgdi_ks 两个目录，现已并入 04_wgdi。）
PUB_ROOT = LAB / "04_wgdi"
PUB_DOT = PUB_ROOT
PUB_KS = PUB_ROOT
WORK_ROOT = LAB / "06_reports" / "wgdi_work" / "self"
BATCH = LAB / "06_reports" / "wgdi_work" / "_self_batch"
#: 早期批次的工作目录。只用来复用已有的自比对结果，不往里写东西。
LEGACY_WORK = LAB / "06_reports" / "wgdi_work" / "Auto_wgdi"

VENDOR = PIPELINE / "vendor"
WGDI_ENTRY = PIPELINE / "bin" / "wgdi_entry.py"
TANDEM_TOOL = PIPELINE / "tools" / "filter_tandem.py"

#: 串联重复过滤开关。默认开启，语义与 generate_wgdi_configs.py 的 ``WGDI_TANDEM``
#: 一致：``WGDI_TANDEM=true`` 表示保留串联重复区块，即关闭过滤。
#: 开启时，``[correspondence]`` / ``[blockks]`` / ``[kspeaks]`` 三节都写
#: ``tandem = false``，并额外生成 ``*.bi.tf.csv`` 供 ``[peaksfit]`` 使用——
#: WGDI 的 peaksfit 本身不吃 tandem 参数，不给它过滤后的表就等于没过滤。
TANDEM_FILTER = os.environ.get("WGDI_TANDEM", "false").strip().lower() != "true"
TANDEM_LENGTH = 200
#: 块内基因对数下限：串联过滤只能删“同染色体近邻”，剩下的大量 5~9 基因短线块
#: 要靠长度阈值清。0 = 不按长度过滤（与 WGDI 的 block_length=5 保持一致）。
MIN_BLOCK = int(os.environ.get("WGDI_MIN_BLOCK", "0") or 0)
ABBREV = PIPELINE / "resources" / "species_abbreviations.tsv"
#: 组装只到 scaffold/contig 级的物种：点图和 Ks 只用染色体级序列，这些一律不跑。
SCAFFOLD_EXCLUDED = PIPELINE / "resources" / "wgdi_scaffold_excluded.tsv"
MPL_CACHE = LAB / "06_reports" / "wgdi_work" / "_mplcache"

DIAMOND = Path(os.environ.get("DIAMOND") or r"D:\ProgramFiles\bioinfo\bin\diamond.exe")
PERL_BIN = Path(os.environ.get("WGDI_PERL_BIN") or r"D:\Git\usr\bin")

#: 需要逐个物种确认存在的四件套后缀。
SUFFIXES = (".pep", ".cds", ".new.gff", ".lens")
#: 出版级点图的最小体积；比这小的基本是空图或截断。
MIN_PNG_BYTES = 10_000
PNG_MAGIC = b"\x89PNG\r\n\x1a\n"

PRINT_LOCK = threading.Lock()
STATUS_LOCK = threading.Lock()
STATUS_PATH = BATCH / "status.tsv"
RUN_LOG = BATCH / "run.log"


def log(message: str) -> None:
    emit(message, to_file=True)


def emit(message: str, *, to_file: bool) -> None:
    """打印一行；``to_file`` 为真时同时追加到批次运行日志。"""

    line = f"[{time.strftime('%Y-%m-%d %H:%M:%S')}] {message}"
    with PRINT_LOCK:
        print(line, flush=True)
        if to_file:
            with RUN_LOG.open("a", encoding="utf-8") as handle:
                handle.write(line + "\n")


def record(row: dict[str, object]) -> None:
    fields = ["code", "order_dir", "stage", "status", "seconds", "detail"]
    with STATUS_LOCK:
        exists = STATUS_PATH.exists()
        with STATUS_PATH.open("a", encoding="utf-8", newline="") as handle:
            writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t")
            if not exists:
                writer.writeheader()
            writer.writerow({key: row.get(key, "") for key in fields})


# --------------------------------------------------------------------------- #
# 解释器与运行环境
# --------------------------------------------------------------------------- #


def _marker_python() -> Path | None:
    """Read ``.wgdi_python``; tolerate a UTF-8 BOM."""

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
    env = os.environ.copy()
    env["PYTHONPATH"] = str(VENDOR)
    try:
        done = subprocess.run(
            [str(python), "-c", "import wgdi"],
            env=env,
            stdout=subprocess.DEVNULL,
            stderr=subprocess.DEVNULL,
            timeout=90,
        )
    except (OSError, subprocess.SubprocessError):
        return False
    return done.returncode == 0


def resolve_python() -> Path:
    """按 显式环境变量 → .wgdi_python → 已知 conda 环境 → 当前解释器 的顺序找。"""

    candidates: list[Path] = []
    if os.environ.get("WGDI_PYTHON"):
        candidates.append(Path(os.environ["WGDI_PYTHON"]))
    marker = _marker_python()
    if marker is not None:
        candidates.append(marker)
    candidates.append(Path(r"D:\Anaconda3\envs\bioinfo_win\python.exe"))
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
        "找不到能 import wgdi 的 Python。请设置 WGDI_PYTHON，"
        "or fix .wgdi_python."
    )


def build_env(python: Path) -> dict[str, str]:
    env = os.environ.copy()
    env["PYTHONPATH"] = str(VENDOR)
    if PERL_BIN.is_dir():
        env["PATH"] = str(PERL_BIN) + os.pathsep + env.get("PATH", "")
    MPL_CACHE.mkdir(parents=True, exist_ok=True)
    env["MPLBACKEND"] = "Agg"
    env["MPLCONFIGDIR"] = str(MPL_CACHE)
    env["PYTHONUTF8"] = "1"
    env["PYTHONIOENCODING"] = "utf-8"
    return env


# --------------------------------------------------------------------------- #
# 物种发现
# --------------------------------------------------------------------------- #


def load_latin() -> dict[str, str]:
    """缩写 -> 完整拉丁名，只用于图上标签；查不到就退回缩写。"""

    latin: dict[str, str] = {}
    if not ABBREV.is_file():
        return latin
    with ABBREV.open(encoding="utf-8") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            code = (row.get("abbreviation") or "").strip()
            name = (row.get("latin_name") or "").strip()
            if code and name:
                latin[code] = name
    return latin


def load_scaffold_exclusions() -> dict[str, str]:
    """scaffold/contig 级物种 -> 原因。清单由 ``resources/wgdi_scaffold_excluded.tsv`` 维护。"""

    excluded: dict[str, str] = {}
    if not SCAFFOLD_EXCLUDED.is_file():
        return excluded
    with SCAFFOLD_EXCLUDED.open(encoding="utf-8") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            code = (row.get("code") or "").strip()
            if code:
                excluded[code] = (row.get("assembly_level") or "").strip()
    return excluded


def discover_species() -> list[dict[str, str]]:
    """扫 ``02_processed_data``：目级布局优先，同时兼容旧的扁平布局。"""

    latin = load_latin()
    species: list[dict[str, str]] = []
    seen: set[str] = set()

    def add(bundle: Path, order_dir: str) -> None:
        code = bundle.name
        if code in seen:
            return
        missing = [
            suffix
            for suffix in SUFFIXES
            if not (bundle / f"{code}{suffix}").is_file()
            or (bundle / f"{code}{suffix}").stat().st_size == 0
        ]
        if missing:
            log(f"跳过 {order_dir}/{code}：缺少 {','.join(missing)}")
            return
        seen.add(code)
        species.append(
            {
                "code": code,
                "order_dir": order_dir,
                "latin": latin.get(code, code),
                "bundle": str(bundle),
            }
        )

    if not DATA_ROOT.is_dir():
        raise SystemExit(f"预处理目录不存在：{DATA_ROOT}")

    for entry in sorted(DATA_ROOT.iterdir()):
        if not entry.is_dir() or entry.name.startswith("."):
            continue
        if "_" in entry.name:  # <中文目>_<拉丁目>
            for bundle in sorted(entry.iterdir()):
                if bundle.is_dir() and not bundle.name.startswith("."):
                    add(bundle, entry.name)
        else:  # 旧的扁平布局
            add(entry, entry.name)

    species.sort(key=lambda item: (item["order_dir"], item["code"]))
    return species


# --------------------------------------------------------------------------- #
# 产物校验
# --------------------------------------------------------------------------- #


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
    def __init__(self, python: Path, threads: int, shards: int, timeout: int, force: bool):
        self.python = python
        self.env = build_env(python)
        self.threads = threads
        self.shards = shards
        self.timeout = timeout
        self.force = force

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

    def filter_tandem(self, code: str, folder: Path) -> tuple[int, int]:
        """生成 ``{code}.bi.tf.csv``：只去掉串联重复区块的 blockinfo。

        规则与 WGDI 的 ``remove_tandem`` 一致（同染色体且起止任一差 <= 200 bp）。
        返回 (保留块数, 剔除块数)；过滤关闭时直接返回原始行数、0。
        """

        source = folder / f"{code}.bi.csv"
        target = folder / f"{code}.bi.tf.csv"
        if not TANDEM_FILTER:
            if target.is_file():
                target.unlink()
            return 0, 0
        rc = self.run(
            [
                self.python, "-u", TANDEM_TOOL,
                source.name, target.name,
                "--tandem-length", str(TANDEM_LENGTH),
                "--min-length", str(MIN_BLOCK),
            ],
            folder,
            folder / "filter_tandem.log",
        )
        if rc != 0 or not target.is_file():
            raise RuntimeError(f"串联重复过滤失败 rc={rc}")
        total = max(0, sum(1 for _ in target.open(encoding="utf-8", errors="replace")) - 1)
        raw = max(0, sum(1 for _ in source.open(encoding="utf-8", errors="replace")) - 1)
        return total, raw - total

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
        # WGDI 的语义：tandem = false 表示“去掉串联重复区块”，true 表示保留。
        tandem_value = "false" if TANDEM_FILTER else "true"
        tandem_length = TANDEM_LENGTH
        # peaksfit 没有 tandem 参数，只能喂过滤后的 blockinfo，否则等于没过滤。
        peaksfit_blockinfo = f"{code}.bi.tf.csv" if TANDEM_FILTER else f"{code}.bi.csv"
        conf.write_text(
            f"""[dotplot]
blast = {code}.blast
gff1 = {code}.new.gff
gff2 = {code}.new.gff
lens1 = {code}.lens
lens2 = {code}.lens
genome1_name = {latin}
genome2_name = {latin}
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
savefile = {code}.icl.part

[ks]
cds_file = {code}.cds
pep_file = {code}.pep
align_software = muscle
pairs_file = {code}.icl
ks_file = {code}.ks

[blockinfo]
blast = {code}.blast
gff1 = {code}.new.gff
gff2 = {code}.new.gff
lens1 = {code}.lens
lens2 = {code}.lens
collinearity = {code}.icl
score = 100
evalue = 1e-5
repeat_number = 20
position = order
ks = {code}.ks
ks_col = ks_NG86
savefile = {code}.bi.csv

[correspondence]
blockinfo = {code}.bi.csv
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
genome1_name = {latin}
genome2_name = {latin}
blockinfo = {code}.bi.csv
pvalue = 0.2
tandem = {tandem_value}
tandem_length = {tandem_length}
markersize = 1
area = 0,2
block_length = 5
figsize = 8,8
savefig = {code}.bk.png

[kspeaks]
blockinfo = {code}.bi.csv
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
        if not db.is_file() or db.stat().st_mtime < pep.stat().st_mtime:
            rc = self.run(
                [DIAMOND, "makedb", "--in", pep.name, "--db", code, "--threads", self.threads],
                folder,
                log_path,
            )
            if rc != 0:
                raise RuntimeError(f"diamond makedb 失败 rc={rc}")
        part = folder / f"{code}.blast.part"
        rc = self.run(
            [
                DIAMOND, "blastp",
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
        folder = WORK_ROOT / item["order_dir"] / item["code"]
        self.stage_inputs(bundle, folder, item["code"])
        conf = self.write_config(item["code"], item["latin"], folder)
        return folder, conf

    # -- 阶段 ------------------------------------------------------------- #

    def dotplot(self, item: dict[str, str]) -> None:
        code = item["code"]
        published = PUB_DOT / item["order_dir"] / code / f"{code}.png"
        folder = WORK_ROOT / item["order_dir"] / code
        # 出版目录里已有合格点图就算完成：早期批次的工作目录布局不同，
        # 用本地标记当条件会让整批重跑。
        if not self.force and valid_png(published):
            return
        started = time.time()
        try:
            folder, conf = self.prepare(item)
            self.ensure_blast(code, folder)
            target = folder / f"{code}.png"
            if self.force or not valid_png(target):
                rc = self.wgdi("-d", conf, folder, folder / "wgdi_dotplot.log")
                if rc != 0 or not valid_png(target):
                    raise RuntimeError(f"wgdi -d 失败 rc={rc}")
            published.parent.mkdir(parents=True, exist_ok=True)
            shutil.copy2(target, published)
            (folder / ".dotplot.done").write_text(
                time.strftime("%Y-%m-%d %H:%M:%S"), encoding="utf-8"
            )
            record({
                "code": code, "order_dir": item["order_dir"], "stage": "dotplot",
                "status": "ok", "seconds": round(time.time() - started, 1), "detail": "",
            })
            log(f"{code} dotplot OK ({time.time() - started:.0f}s)")
        except Exception as exc:  # noqa: BLE001 - 单物种失败不拖垮整批
            record({
                "code": code, "order_dir": item["order_dir"], "stage": "dotplot",
                "status": "fail", "seconds": round(time.time() - started, 1),
                "detail": str(exc)[:300],
            })
            log(f"{code} dotplot FAIL: {exc}")

    def ks(self, item: dict[str, str]) -> None:
        code = item["code"]
        folder = WORK_ROOT / item["order_dir"] / code
        published = PUB_KS / item["order_dir"] / code
        marker = folder / ".ks.done"
        # 以出版目录的产物为准；标记只是本地记录，不能当唯一判据。
        if (
            not self.force
            and ks_rows(published / f"{code}.ks") > 0
            and valid_png(published / f"{code}.kp.png")
        ):
            return
        started = time.time()
        try:
            folder, conf = self.prepare(item)
            self.ensure_blast(code, folder)
            icl = folder / f"{code}.icl"
            if self.force or not icl.is_file() or icl.stat().st_size == 0:
                legacy_icl = LEGACY_WORK / f"{code}_base" / code / f"{code}.icl"
                if (
                    not self.force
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
            blocks = read_icl_blocks(icl)
            total_pairs = sum(len(block) - 1 for block in blocks)
            if total_pairs <= 0:
                raise RuntimeError("共线性结果里没有基因对")
            # 上次被杀在画图阶段时 .ks 已经算完，不必重算几万个基因对。
            existing_rows = 0 if self.force else ks_rows(folder / f"{code}.ks")
            merged = existing_rows or self.run_ks_shards(code, folder, blocks, total_pairs)
            if merged == 0:
                raise RuntimeError("Ks 合并后没有有效行")
            rc = self.wgdi("-bi", conf, folder, folder / "wgdi_ks_figs.log")
            blockinfo = folder / f"{code}.bi.csv"
            if rc != 0 or not (blockinfo.is_file() and blockinfo.stat().st_size > 0):
                raise RuntimeError(f"wgdi -bi 失败 rc={rc}")
            kept, removed = self.filter_tandem(code, folder)
            if TANDEM_FILTER:
                log(f"{code} 串联重复过滤：{removed}/{kept + removed} 块被剔除，保留 {kept} 块")
            # 三个吃 tandem 的阶段：显式带 --remove-tandem，不依赖配置文件是否写全。
            tandem_args = ["--remove-tandem"] if TANDEM_FILTER else []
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
            record({
                "code": code, "order_dir": item["order_dir"], "stage": "ks",
                "status": "ok", "seconds": round(time.time() - started, 1),
                "detail": f"pairs={merged}",
            })
            log(f"{code} ks OK pairs={merged} ({time.time() - started:.0f}s)")
        except Exception as exc:  # noqa: BLE001
            record({
                "code": code, "order_dir": item["order_dir"], "stage": "ks",
                "status": "fail", "seconds": round(time.time() - started, 1),
                "detail": str(exc)[:300],
            })
            log(f"{code} ks FAIL: {exc}")

    def run_ks_shards(self, code: str, folder: Path, blocks: list[list[str]], total_pairs: int) -> int:
        """把共线性块切成若干片并行算 Ks，再合并回一份 ``.ks``。"""

        workers = max(1, min(self.shards, math.ceil(total_pairs / 2000)))
        shards: list[list[list[str]]] = [[] for _ in range(workers)]
        for index, block in enumerate(blocks):
            shards[index % workers].append(block)

        def one(index: int, part: list[list[str]]) -> tuple[int, Path]:
            shard_dir = folder / f"ks_shard_{index + 1}"
            shard_dir.mkdir(parents=True, exist_ok=True)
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
                seen.add(key)
                rows.append(parts)
    rows.sort(key=lambda items: (items[0], items[1]))
    with target.open("w", encoding="utf-8", newline="\n") as handle:
        handle.write("id1\tid2\tka_NG86\tks_NG86\tka_YN00\tks_YN00\n")
        for row in rows:
            handle.write("\t".join(row[:6]) + "\n")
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
# 入口
# --------------------------------------------------------------------------- #


def main() -> int:
    parser = argparse.ArgumentParser(
        description="种内（自比对）WGDI 批处理：点图 + Ks",
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    parser.add_argument("--stage", choices=["dotplot", "ks", "all"], default="all")
    parser.add_argument("--workers", type=int, default=4, help="同时处理几个物种")
    parser.add_argument("--threads", type=int, default=4, help="DIAMOND / 共线性线程数")
    parser.add_argument("--shards", type=int, default=4, help="每物种 Ks 分片数")
    parser.add_argument("--timeout", type=int, default=7200, help="单条命令超时（秒）")
    parser.add_argument("--codes", default="", help="只跑指定缩写，逗号分隔")
    parser.add_argument("--orders", default="", help="只跑指定目目录，逗号分隔")
    parser.add_argument("--limit", type=int, default=0, help="只跑前 N 个（试跑用）")
    parser.add_argument("--force", action="store_true", help="忽略已有产物，重做")
    parser.add_argument(
        "--include-scaffolds",
        action="store_true",
        help="连 scaffold/contig 级物种一起跑（默认按资源清单排除）",
    )
    parser.add_argument("--dry-run", action="store_true", help="只列出将处理的物种")
    args = parser.parse_args()

    BATCH.mkdir(parents=True, exist_ok=True)
    python = resolve_python()
    species = discover_species()
    if not args.include_scaffolds:
        excluded = load_scaffold_exclusions()
        dropped = [item for item in species if item["code"] in excluded]
        species = [item for item in species if item["code"] not in excluded]
        if dropped:
            emit(
                f"按 scaffold 清单排除 {len(dropped)} 个物种："
                + ",".join(item["code"] for item in dropped),
                to_file=not args.dry_run,
            )
    if args.codes:
        wanted = {part.strip() for part in args.codes.split(",") if part.strip()}
        species = [item for item in species if item["code"] in wanted]
    if args.orders:
        wanted_orders = {part.strip() for part in args.orders.split(",") if part.strip()}
        species = [item for item in species if item["order_dir"] in wanted_orders]
    if args.limit:
        species = species[: args.limit]
    if not species:
        log("没有匹配到任何物种")
        return 2

    emit(
        f"发现 {len(species)} 个物种；python={python} "
        f"workers={args.workers} threads={args.threads} shards={args.shards}",
        to_file=not args.dry_run,
    )
    if args.dry_run:
        for item in species:
            print(f"{item['order_dir']}\t{item['code']}\t{item['latin']}")
        return 0

    runner = Runner(python, args.threads, args.shards, args.timeout, args.force)
    stages = ["dotplot", "ks"] if args.stage == "all" else [args.stage]
    failed_total = 0

    for stage in stages:
        todo = species
        log(f"{stage}: 待处理 {len(todo)} 个")
        started = time.time()
        with ThreadPoolExecutor(max_workers=args.workers) as pool:
            futures = [
                pool.submit(runner.dotplot if stage == "dotplot" else runner.ks, item)
                for item in todo
            ]
            for future in as_completed(futures):
                future.result()
        log(f"{stage} 结束，用时 {(time.time() - started) / 60:.1f} 分钟")

    # 汇总本次运行里出现的失败，交给调用方决定是否重跑
    if STATUS_PATH.is_file():
        with STATUS_PATH.open(encoding="utf-8") as handle:
            for row in csv.DictReader(handle, delimiter="\t"):
                if row.get("status") == "fail":
                    failed_total += 1
    log(f"状态表：{STATUS_PATH}（历史累计失败记录 {failed_total} 条）")
    return 0


if __name__ == "__main__":
    sys.exit(main())
