#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
step5_concat_alignments.py —— 把单拷贝直系同源基因(SNCOG)的多序列比对拼接成超矩阵

输入：一个目录，里面每个文件是一个 OG 的多序列比对（FASTA 格式，已对齐）
输出：
  <prefix>.fa          串联超矩阵（FASTA，IQ-TREE/FastTree 可直接读）
  <prefix>.partitions  分区文件（IQ-TREE -p 用；FAST 格式，无模型行时配合 -m MFP）
  <prefix>.occupancy.tsv  每个 OG 的物种覆盖情况（查缺漏用）
  <prefix>.log         拼接报告

序列命名约定：蛋白 ID 必须以“物种代码 + 分隔符”开头，例如 Ath_AT1G01010、Zm-B73v4_xxx
分隔符默认 _ | . 三种；可用 --sep 限定。物种代码清单来自 --species-list。

用法示例：
  python3 step5_concat_alignments.py \
      --aln-dir 05_tree/aln_trimmed \
      --species-list species.list \
      --out-prefix 05_tree/supermatrix
"""
from __future__ import annotations

import argparse
import os
import re
import sys
from collections import defaultdict

SEP_DEFAULT = ["_", "|", "."]


def read_species(path):
    codes, extra = [], {}
    with open(path, encoding="utf-8") as fh:
        for ln in fh:
            ln = ln.split("#")[0].strip()
            if not ln:
                continue
            parts = re.split(r"[\t,]+|\s{2,}", ln)
            if len(parts) == 1:
                parts = ln.split()
            code = parts[0].strip()
            codes.append(code)
            extra[code] = parts[1:]
    return codes, extra


def read_fasta(path):
    seqs, name, buf = [], None, []
    with open(path, encoding="utf-8", errors="replace") as fh:
        for ln in fh:
            ln = ln.rstrip("\n\r")
            if ln.startswith(">"):
                if name is not None:
                    seqs.append((name, "".join(buf)))
                name = ln[1:].strip()
                buf = []
            else:
                buf.append(ln.strip())
    if name is not None:
        seqs.append((name, "".join(buf)))
    return seqs


def match_species(header, codes, seps):
    """最长前缀匹配：header == code 或 code+sep 开头"""
    best = None
    for c in codes:
        if header == c:
            cand = c
        else:
            ok = any(header.startswith(c + s) for s in seps)
            if not ok:
                continue
            cand = c
        if best is None or len(cand) > len(best):
            best = cand
    return best


def main():
    ap = argparse.ArgumentParser(description="SNCOG 比对拼接为超矩阵")
    ap.add_argument("--aln-dir", required=True, help="每个 OG 一个已对齐 FASTA 的目录")
    ap.add_argument("--species-list", required=True, help="物种代码清单（每行第一个字段为代码）")
    ap.add_argument("--out-prefix", required=True, help="输出前缀，如 05_tree/supermatrix")
    ap.add_argument("--min-occ", type=float, default=1.0,
                    help="OG 最低物种覆盖比例，默认1.0(必须全物种)；<1 时缺失用 gap 填补")
    ap.add_argument("--sep", default="_|.",
                    help="蛋白ID中物种代码后的分隔符字符集，默认 _ | .（可写多个字符，如 '_|.')")
    ap.add_argument("--exts", default=".fa,.fasta,.fas,.aln,.fna",
                    help="识别的比对文件后缀")
    ap.add_argument("--max-missing-per-species", type=float, default=0.3,
                    help="某物种缺失比例超过该值则报警（只警告不删除）")
    args = ap.parse_args()

    seps = [c for c in args.sep if c not in ",\t "] or SEP_DEFAULT
    codes, extra = read_species(args.species_list)
    if not codes:
        sys.exit("[错误] 物种清单为空")
    dup = [c for c in set(codes) if codes.count(c) > 1]
    if dup:
        sys.exit(f"[错误] 物种代码重复: {dup}")

    exts = [e.strip() for e in args.exts.split(",") if e.strip()]
    files = sorted(
        f for f in os.listdir(args.aln_dir)
        if any(f.endswith(e) for e in exts) and os.path.isfile(os.path.join(args.aln_dir, f))
    )
    if not files:
        sys.exit(f"[错误] {args.aln_dir} 下没有匹配的比对文件（后缀 {exts}）")

    og_data, occ_rows, problems = {}, [], []
    dropped = []
    for f in files:
        og = os.path.splitext(os.path.basename(f))[0]
        seqs = read_fasta(os.path.join(args.aln_dir, f))
        per_sp = {}
        for header, seq in seqs:
            sp = match_species(header, codes, seps)
            if sp is None:
                problems.append(f"{og}: 表头无法归属物种 -> {header[:60]}")
                continue
            if sp in per_sp:
                problems.append(f"{og}: 物种 {sp} 出现多条序列，保留最长者")
                if len(seq) <= len(per_sp[sp]):
                    continue
            per_sp[sp] = seq
        occ = len(per_sp) / len(codes)
        occ_rows.append({
            "og": og, "n_species": len(per_sp), "occupancy": occ,
            "missing": ",".join(c for c in codes if c not in per_sp),
        })
        if occ < args.min_occ:
            dropped.append(og)
            continue
        # 长度对齐（比对应等长，异常时用 gap 补齐）
        lens = {len(v) for v in per_sp.values()}
        if len(lens) > 1:
            L = max(lens)
            problems.append(f"{og}: 序列长度不一致 {sorted(lens)}，已用 gap 补齐到 {L}")
            for k, v in per_sp.items():
                per_sp[k] = v + "-" * (L - len(v))
        og_data[og] = per_sp

    if not og_data:
        sys.exit("[错误] 没有任何 OG 通过覆盖度筛选，检查物种代码与序列命名")

    ogs = sorted(og_data)
    parts, cursor, part_lines, total_len = [], 1, [], 0
    for og in ogs:
        L = len(next(iter(og_data[og].values())))
        part_lines.append(f"{og} = {cursor}-{cursor + L - 1}")
        cursor += L
        total_len += L

    # 物种缺失统计
    miss_by_sp = defaultdict(int)
    for og in ogs:
        for c in codes:
            if c not in og_data[og]:
                miss_by_sp[c] += 1
    for c in codes:
        r = miss_by_sp[c] / len(ogs)
        if r > args.max_missing_per_species:
            print(f"[警告] {c} 缺失 {miss_by_sp[c]}/{len(ogs)} ({r:.1%}) 的 OG，"
                  f"该物种树位置可能不稳（建议补 pep 或做更严格的 orthofinder 筛选）")

    os.makedirs(os.path.dirname(os.path.abspath(args.out_prefix)), exist_ok=True)
    with open(args.out_prefix + ".fa", "w", encoding="utf-8") as fh:
        for c in codes:
            s = "".join(og_data[og].get(c, "-" * len(next(iter(og_data[og].values()))) )
                        for og in ogs)
            fh.write(f">{c}\n")
            for i in range(0, len(s), 60):
                fh.write(s[i:i + 60] + "\n")
    with open(args.out_prefix + ".partitions", "w", encoding="utf-8") as fh:

        fh.write("\n".join(part_lines) + "\n")
    with open(args.out_prefix + ".occupancy.tsv", "w", encoding="utf-8") as fh:
        fh.write("OG\tn_species\toccupancy\tmissing_species\n")
        for r in occ_rows:
            fh.write(f"{r['og']}\t{r['n_species']}\t{r['occupancy']:.4f}\t{r['missing']}\n")

    with open(args.out_prefix + ".log", "w", encoding="utf-8") as fh:
        fh.write(f"OG 总数(输入)\t{len(files)}\n"
                 f"OG 使用\t{len(ogs)}\n"
                 f"OG 被剔除(覆盖度<{args.min_occ})\t{len(dropped)}\n"
                 f"物种数\t{len(codes)}\n"
                 f"超矩阵长度\t{total_len}\n"
                 f"分区数\t{len(part_lines)}\n")
        if dropped:
            fh.write("剔除OG\t" + ",".join(dropped[:50]) + ("..." if len(dropped) > 50 else "") + "\n")
        if problems:
            fh.write("异常\n" + "\n".join(problems[:200]) + "\n")

    print(f"[完成] OG使用 {len(ogs)}/{len(files)}，物种 {len(codes)}，"
          f"超矩阵 {total_len} 列 -> {args.out_prefix}.fa")
    if problems:
        print(f"[提示] {len(problems)} 条异常已写入 {args.out_prefix}.log")


if __name__ == "__main__":
    main()
