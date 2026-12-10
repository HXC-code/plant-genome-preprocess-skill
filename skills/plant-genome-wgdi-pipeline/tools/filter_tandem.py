#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""按 WGDI 的口径过滤串联重复区块（tandem duplication blocks）。

规则与上游 ``wgdi`` 的 ``block_correspondence.remove_tandem`` /
``block_ks.remove_tandem`` / ``ks_peaks.remove_tandem`` 完全一致：

    同一个染色体（chr1 == chr2）且
    |start1 - start2| <= tandem_length 或 |end1 - end2| <= tandem_length

满足任一条即为串联重复区块，整块剔除。只依赖标准库，任何 Python 3 都能跑。

用法::

    python filter_tandem.py in.bi.csv out.bi.tf.csv
    python filter_tandem.py in.bi.csv out.bi.tf.csv --tandem-length 200

输出到 stderr 的统计行格式固定，方便 run.sh 的日志里 grep::

    tandem filter: total=335 removed=200 kept=135
"""

from __future__ import annotations

import argparse
import csv
import sys

DEFAULT_TANDEM_LENGTH = 200


def is_tandem(row: dict[str, str], tandem_length: int = DEFAULT_TANDEM_LENGTH) -> bool:
    """判断一行 blockinfo 是否为串联重复区块。缺列/脏数据一律按“非串联”保留。"""

    try:
        if str(row["chr1"]) != str(row["chr2"]):
            return False
        d_start = abs(float(row["start1"]) - float(row["start2"]))
        d_end = abs(float(row["end1"]) - float(row["end2"]))
    except (KeyError, TypeError, ValueError):
        return False
    return d_start <= tandem_length or d_end <= tandem_length


def filter_rows(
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
            if is_tandem(row, tandem_length):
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


def write_rows(destination: str, fieldnames: list[str], rows: list[dict[str, str]]) -> None:
    with open(destination, "w", encoding="utf-8", newline="\n") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames, lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def main() -> int:
    parser = argparse.ArgumentParser(description="过滤 WGDI blockinfo 中的串联重复区块")
    parser.add_argument("source", help="输入 blockinfo（*.bi.csv）")
    parser.add_argument("destination", help="输出 blockinfo（只去掉串联重复块）")
    parser.add_argument(
        "--tandem-length",
        type=int,
        default=DEFAULT_TANDEM_LENGTH,
        help=f"串联重复的坐标容差，默认 {DEFAULT_TANDEM_LENGTH}（WGDI 的基因序单位，与 WGDI 一致）",
    )
    parser.add_argument(
        "--min-length",
        type=int,
        default=0,
        help="块内基因对数下限，小于它的短线块一并剔除；0 表示不按长度过滤",
    )
    args = parser.parse_args()

    fieldnames, kept, removed, short = filter_rows(
        args.source, args.tandem_length, args.min_length
    )
    write_rows(args.destination, fieldnames, kept)
    print(
        f"tandem filter: total={len(kept) + removed + short} tandem_removed={removed} "
        f"short_removed={short} kept={len(kept)}",
        file=sys.stderr,
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
