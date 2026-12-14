"""串联重复清洗：基因对层与区块层，两个判据、三个落点。

* 第一道 基因对层 :func:`filter_blast_pairs` —— MCScanX 相邻同源定义（Wang et
  al. 2012, NAR）：同染色体、基因序差 <= ``max_intervening + 1`` 的同源对整行
  剔除，作用于 ``-icl``/``-d``/``-bi`` 的输入 blast，是最早的源头清洗。
  0 = 严格相邻（默认），10 = 连近端重复一起去。自比对对角线保留。
* 第二道 区块层 :func:`filter_icl_blocks` 与 :func:`filter_blockinfo` —— WGDI
  2022 论文标准（Sun et al., Molecular Plant, DOI:
  10.1016/j.molp.2022.10.018）：同染色体且起点或终点差 <= ``tandem_length``
  （基因序单位，默认 200）的共线性区块整块剔除。

  同一判据落两次是有意的。``.icl`` 那次发生在 ``-ks`` 之前，决定 Ks 算不算
  这些块；``.bi.tf.csv`` 那次是幂等复核，正常情况下剔除数为 0。反过来做
  （先算 Ks 再删块）的话，``.ks`` 里会永久留着注定要丢的基因对，下游拿它做
  Ks 分布会把低 Ks 峰顶起来。
* 第三道 WGDI 内建 ``remove_tandem``（``-c``/``-bk``/``-kp`` 带
  ``--remove-tandem``）。``peaksfit`` 没有这个参数——它源码里就没有 tandem
  字段，写了也是静默无效，只能靠喂过滤后的 blockinfo。

判据互不替代、可叠加。只依赖标准库。stderr 统计行格式固定，便于日志 grep::

    icl filter: total=9 tandem_removed=7 kept=2
    tandem filter: total=2 tandem_removed=0 short_removed=0 kept=2
    tandem pairs filter: total=68019 removed=369 kept=67650
"""

from __future__ import annotations

import argparse
import csv
import os
import sys
from collections.abc import Mapping

DEFAULT_TANDEM_LENGTH = 200


def _same_file(left: str, right: str) -> bool:
    """逐块比内容。先比大小，绝大多数“没变”的情况一步就返回。"""
    try:
        if os.path.getsize(left) != os.path.getsize(right):
            return False
    except OSError:
        return False
    with open(left, "rb") as first, open(right, "rb") as second:
        while True:
            block_a = first.read(1 << 20)
            block_b = second.read(1 << 20)
            if block_a != block_b:
                return False
            if not block_a:
                return True


def _commit(part: str, target: str) -> bool:
    """把临时文件换到位；内容一致就丢弃临时文件，**保住目标文件的 mtime**。

    下游两处判过期都靠 mtime：``collinearity_is_stale`` 决定 ``-icl`` 要不要重算，
    产物复用闸用 ``size:mtime_ns`` 当输入指纹。每次都无脑重写会让这两处永远判
    “变了”，断点续跑直接失效，每次都得从头再算一遍。
    """
    if _same_file(part, target):
        os.remove(part)
        return False
    os.replace(part, target)
    return True


# --------------------------------------------------------------------------- #
# 区块层（blockinfo）
# --------------------------------------------------------------------------- #


def is_tandem_block(
    row: Mapping[str, str | int | float],
    tandem_length: int = DEFAULT_TANDEM_LENGTH,
) -> bool:
    """判断一行 blockinfo 是否为串联重复区块。缺列/脏数据一律按“非串联”保留。"""
    try:
        if str(row["chr1"]) != str(row["chr2"]):
            return False
        d_start = abs(float(row["start1"]) - float(row["start2"]))
        d_end = abs(float(row["end1"]) - float(row["end2"]))
    except (KeyError, TypeError, ValueError):
        return False
    return d_start <= tandem_length or d_end <= tandem_length


def filter_blockinfo(
    source: str,
    tandem_length: int = DEFAULT_TANDEM_LENGTH,
    min_length: int = 0,
) -> tuple[list[str], list[dict[str, str]], int, int]:
    """读入 blockinfo，返回 (表头, 保留行, 串联剔除数, 短块剔除数)。

    ``min_length`` > 0 时，块内基因对数少于它的块也一并剔除——短线块几乎都是
    局部复制/弱共线性，留着会把低 Ks 区顶起来。
    """
    with open(source, encoding="utf-8", errors="replace", newline="") as handle:
        reader = csv.DictReader(handle)
        fieldnames = list(reader.fieldnames or [])
        if not fieldnames:
            raise SystemExit(f"错误：{source} 没有表头，不像 WGDI 的 blockinfo 文件")
        kept: list[dict[str, str]] = []
        removed = 0
        short = 0
        for row in reader:
            if is_tandem_block(row, tandem_length):
                removed += 1
                continue
            if min_length > 0:
                try:
                    if int(float(row.get("length", "0"))) < min_length:
                        short += 1
                        continue
                except (TypeError, ValueError):
                    pass
            kept.append(row)
    return fieldnames, kept, removed, short


def write_blockinfo(destination: str, fieldnames: list[str], rows: list[dict[str, str]]) -> None:
    part = destination + ".part"
    with open(part, "w", encoding="utf-8", newline="\n") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames, lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    _commit(part, destination)


def filter_tandem_main(argv: list[str] | None = None) -> int:
    """CLI：``filter-tandem in.bi.csv out.bi.tf.csv [--tandem-length N] [--min-length N]``。"""
    parser = argparse.ArgumentParser(description="过滤 WGDI blockinfo 中的串联重复区块")
    parser.add_argument("source", help="输入 blockinfo（*.bi.csv）")
    parser.add_argument("destination", help="输出 blockinfo（只去掉串联重复块）")
    parser.add_argument(
        "--tandem-length",
        type=int,
        default=DEFAULT_TANDEM_LENGTH,
        help=f"串联重复的坐标容差，默认 {DEFAULT_TANDEM_LENGTH}（WGDI 的基因序单位）",
    )
    parser.add_argument(
        "--min-length",
        type=int,
        default=0,
        help="块内基因对数下限，小于它的短线块一并剔除；0 表示不按长度过滤",
    )
    args = parser.parse_args(argv)

    fieldnames, kept, removed, short = filter_blockinfo(
        args.source, args.tandem_length, args.min_length
    )
    write_blockinfo(args.destination, fieldnames, kept)
    print(
        f"tandem filter: total={len(kept) + removed + short} tandem_removed={removed} "
        f"short_removed={short} kept={len(kept)}",
        file=sys.stderr,
    )
    return 0


# --------------------------------------------------------------------------- #
# 区块层提前落点（collinearity / icl），比 blockinfo 早一步，直接决定 Ks 算不算
# --------------------------------------------------------------------------- #


def read_icl_blocks(path: str) -> list[tuple[str, str, str, list[str]]]:
    """把 WGDI 的 ``.icl`` 切成块：``(header, chr1, chr2, 行列表)``。

    头部认不出来（缺 ``chr1&chr2`` 或 ``plus/minus``）时该块的染色体留空，
    调用方会按“非串联”保留。宁可漏删交给 blockinfo 复核，也不要误删。
    """
    blocks: list[tuple[str, str, str, list[str]]] = []
    header = ""
    chrom1 = chrom2 = ""
    rows: list[str] = []

    def flush() -> None:
        if header and rows:
            blocks.append((header, chrom1, chrom2, rows))

    with open(path, encoding="utf-8", errors="replace") as handle:
        for line in handle:
            if line.startswith("# Alignment"):
                flush()
                header = line
                rows = []
                chrom1 = chrom2 = ""
                tokens = line.split()
                if len(tokens) >= 2 and tokens[-1] in {"plus", "minus"} and "&" in tokens[-2]:
                    chrom1, chrom2 = tokens[-2].split("&", 1)
            elif line.strip() and header:
                rows.append(line)
    flush()
    return blocks


def icl_block_bounds(rows: list[str]) -> tuple[float, float, float, float] | None:
    """取块的首末行 order，口径照抄 WGDI ``block_info.block_position``。

    它用的是 ``array[0]`` / ``array[-1]``，不是 min/max：minus 方向块里
    ``start > end`` 属于正常，改写成 min/max 会让判据在边界上漂。
    """
    try:
        first = rows[0].split()
        last = rows[-1].split()
        return float(first[1]), float(last[1]), float(first[3]), float(last[3])
    except (IndexError, ValueError):
        return None


def filter_icl_blocks(
    source: str, target: str, tandem_length: int = DEFAULT_TANDEM_LENGTH
) -> tuple[int, int, int]:
    """在 ``-ks`` 之前把串联重复共线性块整块剔除，返回 (total, removed, kept)。

    判据直接复用 :func:`is_tandem_block`，与 blockinfo 层同一个函数，不存在
    两套阈值。坐标由块首末行还原，因此结果与 blockinfo 层删的块一致——差别
    只在这道早，Ks 根本不去算注定要丢的基因对。
    """
    blocks = read_icl_blocks(source)
    kept: list[tuple[str, str, str, list[str]]] = []
    removed = 0
    for header, chrom1, chrom2, rows in blocks:
        # 头部认不出染色体时不能当成“同染色体”去比坐标，否则会把整块误删。
        # 这种情况保留，交给 blockinfo 层复核。
        if not chrom1 or not chrom2:
            kept.append((header, chrom1, chrom2, rows))
            continue
        bounds = icl_block_bounds(rows)
        if bounds is None:
            kept.append((header, chrom1, chrom2, rows))
            continue
        start1, end1, start2, end2 = bounds
        if is_tandem_block(
            {
                "chr1": chrom1,
                "start1": start1,
                "end1": end1,
                "chr2": chrom2,
                "start2": start2,
                "end2": end2,
            },
            tandem_length,
        ):
            removed += 1
            continue
        kept.append((header, chrom1, chrom2, rows))
    part = target + ".part"
    with open(part, "w", encoding="utf-8", newline="\n") as handle:
        for header, _chrom1, _chrom2, rows in kept:
            handle.write(header if header.endswith("\n") else header + "\n")
            handle.writelines(rows)
    _commit(part, target)
    return len(blocks), removed, len(kept)

def filter_icl_main(argv: list[str] | None = None) -> int:
    """CLI：``filter-icl in.icl out.icl.tf [--tandem-length N]``。"""
    parser = argparse.ArgumentParser(
        description="过滤 WGDI 共线性文件中的串联重复区块（Ks 之前的一道）"
    )
    parser.add_argument("source", help="输入共线性（*.icl）")
    parser.add_argument("destination", help="输出共线性（只去掉串联重复块）")
    parser.add_argument(
        "--tandem-length",
        type=int,
        default=DEFAULT_TANDEM_LENGTH,
        help=f"串联重复的坐标容差，默认 {DEFAULT_TANDEM_LENGTH}（WGDI 的基因序单位）",
    )
    args = parser.parse_args(argv)

    total, removed, kept = filter_icl_blocks(args.source, args.destination, args.tandem_length)
    print(
        f"icl filter: total={total} tandem_removed={removed} kept={kept}",
        file=sys.stderr,
    )
    return 0


# --------------------------------------------------------------------------- #
# 基因对层（blast）
# --------------------------------------------------------------------------- #


def load_gff_positions(path: str) -> dict[str, tuple[str, int]]:
    """gene -> (chr, order)。WGDI 简化 7 列 gff，用第 6 列 order 作基因序。脏行跳过。"""
    pos: dict[str, tuple[str, int]] = {}
    with open(path, encoding="utf-8", errors="replace") as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) < 6:
                continue
            try:
                pos[f[1]] = (f[0], int(f[5]))
            except ValueError:
                continue
    return pos


def is_tandem_pair(
    g1: str, g2: str, pos: dict[str, tuple[str, int]], max_intervening: int
) -> bool:
    if g1 == g2:
        return False  # 自比对保留
    p1, p2 = pos.get(g1), pos.get(g2)
    if p1 is None or p2 is None:
        return False  # 不在 gff 里的基因一律保留
    if p1[0] != p2[0]:
        return False  # 不同染色体不算串联
    return abs(p1[1] - p2[1]) - 1 <= max_intervening


def filter_blast_pairs(
    source: str, gff: str, target: str, max_intervening: int = 0
) -> tuple[int, int, int]:
    """源头清洗，返回 (total, removed, kept)。输入 blast 为 12 列 outfmt6 无表头。"""
    pos = load_gff_positions(gff)
    total = removed = 0
    part = target + ".part"
    with open(source, encoding="utf-8", errors="replace") as fin, \
         open(part, "w", encoding="utf-8", newline="\n") as fout:
        for line in fin:
            if not line.strip():
                continue
            total += 1
            f = line.rstrip("\n").split("\t")
            if len(f) >= 2 and is_tandem_pair(f[0], f[1], pos, max_intervening):
                removed += 1
                continue
            fout.write(line if line.endswith("\n") else line + "\n")
    _commit(part, target)
    return total, removed, total - removed


def filter_tandem_pairs_main(argv: list[str] | None = None) -> int:
    """CLI：``filter-tandem-pairs in.blast in.new.gff out.blast.tf [--max-intervening N]``。"""
    ap = argparse.ArgumentParser(description="源头级串联/近端同源基因对清洗（作用于 blast）")
    ap.add_argument("source", help="输入 blast（12 列 outfmt6）")
    ap.add_argument("gff", help="WGDI 简化 gff（提供 chr 与基因序）")
    ap.add_argument("target", help="输出清洗后的 blast")
    ap.add_argument("--max-intervening", type=int, default=0,
                    help="中间允许间隔的基因数；0=严格相邻 tandem（默认），10=含近端")
    args = ap.parse_args(argv)

    total, removed, kept = filter_blast_pairs(
        args.source, args.gff, args.target, args.max_intervening
    )
    print(f"tandem pairs filter: total={total} removed={removed} kept={kept}", file=sys.stderr)
    return 0