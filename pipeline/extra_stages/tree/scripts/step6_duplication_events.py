#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
step6_duplication_events.py —— 第 6 步(后半)：把 WGDI 的 Ks / 共线性块 归并到系统树节点，
给出“加倍事件发生在树的哪个节点”的证据表（可复核、可人工推翻）

原理（务必先读懂，否则会误读结论）：
  - WGDI 对每对物种(A,B) 算出共线性块 + 每个直系同源基因对的 Ks
  - Ks 分布的峰 = 历史上某次重复事件（WGD/WGT）留下的“同义替换”信号
  - 同一对物种的峰常对应多个事件（例如十字花科 γ/σ/α 三次）
  - 判定“事件发生在哪个节点”的实用方法：
        ① 若 A、B 的 MRCA 节点为 N，而 (A,B) 出现峰 P；
        ② 则再找 N 下其它物种对是否也有同一峰 P（值相差 < --peak-tol 视为同一峰）
        ③ 多对一致 → 该事件大概率在 N 或其下游（作为“节点候选事件”报出）
        ④ 单对出现 → 只能算“该对共有峰”，不足以定节点
  - 物种自身比对 (A,A) 的峰 = 该物种独立发生的 WGD，标在末端分支上

⚠ Ks 只给相对时间，绝对值受基因集/比对/物种影响，跨论文比较必须统一基因集重新算，
   绝不要直接拿不同论文的 Ks 数值对齐。脚本输出的是“证据”，结论仍需你按文献核对。

输入（--wgdi-dir 下，文件名按 WGDI 默认 <A>.<B>.ks / <A>.<B>.collinearity）：
  - *.ks              Ks 结果（自动识别数值列；也可 --ks-col 指定）
  - *.collinearity    共线性块（用于统计块数，可选；没有则跳过块数统计）

用法：
  python3 step6_duplication_events.py \
      --tree 05_tree/tree_final.nwk --wgdi-dir 04_wgdi --outdir 05_tree/dup_nodes
"""
from __future__ import annotations

import argparse
import glob
import os
import re
import sys
from collections import defaultdict

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import tree_lib as tl


# ---------------------------------------------------------------- 读树 + MRCA
def build_node_index(root):
    """给每个节点一个稳定 id：叶=物种名；内部节点优先用原标签，纯数字标签(如95)视为支持值，
    自动改用 N1..Nk 命名并单独记录支持值"""
    ids, supports, counter = {}, {}, [0]
    for nd in tl.postorder(root):
        if nd.is_leaf():
            continue
        nm = (nd.name or "").strip()
        if nm and not re.fullmatch(r"[0-9.]+", nm):
            ids[id(nd)] = nm
        else:
            counter[0] += 1
            ids[id(nd)] = f"N{counter[0]}"
            if nm:
                supports[ids[id(nd)]] = nm
    return ids, supports


def ancestor_map(root, ids):
    """叶名 -> 从叶到根的节点 id 路径"""
    paths = {}
    for l in root.leaves():
        path = []
        nd = l
        while nd is not None:
            if not nd.is_leaf():
                path.append(ids[id(nd)])
            nd = nd.parent
        paths[l.name] = path  # 由近及远
    return paths


def mrca(a, b, paths):
    pa, pb = paths[a], paths[b]
    for na in pa:
        if na in pb:
            return na
    return None


# ---------------------------------------------------------------- WGDI 解析
GENE_TOKEN = re.compile(r"^[A-Za-z0-9_.\-:|]+$")


def parse_ks_file(path, ks_max=5.0, ks_col=None):
    """返回 (pair(A,B) 或 None, np.array(Ks))"""
    vals, ks_idx, ncol_seen = [], None, None
    header_pair = None
    with open(path, encoding="utf-8", errors="replace") as fh:
        for ln in fh:
            if not ln.strip():
                continue
            if ln.startswith("#"):
                toks = re.split(r"[\s,&\t]+", ln.lstrip("#").strip())
                toks = [t for t in toks if t and not t.isdigit()]
                if len(toks) >= 2:
                    header_pair = (toks[0], toks[1])
                continue
            toks = re.split(r"[\t ]+", ln.strip())
            if len(toks) < 2:
                continue
            if ks_idx is None and ks_col is None:
                cand = []
                for i, t in enumerate(toks):
                    try:
                        v = float(t)
                    except ValueError:
                        continue
                    if 0.0 < v < ks_max or v == 0.0:
                        cand.append(i)
                # 第一个形如整数的列通常是 block id，跳过
                for i in cand:
                    if not re.fullmatch(r"\d+", toks[i]):
                        ks_idx = i
                        break
                if ks_idx is None and cand:
                    ks_idx = cand[-1]
                ncol_seen = len(toks)
            elif ks_col is not None:
                ks_idx = ks_col - 1
            if ks_idx is not None and ks_idx < len(toks):
                try:
                    vals.append(float(toks[ks_idx]))
                except ValueError:
                    pass
    arr = np.array(vals, dtype=float)
    arr = arr[(arr >= 0) & (arr < ks_max * 1.5)]
    return header_pair, arr


def parse_collinearity(path):
    """统计块数 + 基因对数"""
    n_blocks = n_pairs = 0
    with open(path, encoding="utf-8", errors="replace") as fh:
        for ln in fh:
            s = ln.strip()
            if not s or s.startswith("#"):
                continue
            if re.match(r"^\d+\s*:", s):
                n_blocks += 1
            else:
                n_pairs += 1
    return n_blocks, n_pairs


def pair_from_filename(fn):
    base = os.path.basename(fn)
    for ext in (".ks", ".collinearity", ".collinearity.gz"):
        if base.endswith(ext):
            base = base[: -len(ext)]
            break
    if "." in base:
        a, _, b = base.partition(".")
        return a, b
    return None, None


# ---------------------------------------------------------------- 峰检测
def find_peaks(vals, bin_w=0.05, ks_max=5.0, max_peaks=3, min_count=10):
    if len(vals) < min_count:
        return [], None
    bins = np.arange(0, ks_max + bin_w, bin_w)
    h, edges = np.histogram(np.clip(vals, 0, ks_max), bins=bins)
    if h.sum() == 0:
        return [], None
    # 高斯平滑（核宽 1 bin）
    k = np.array([0.25, 0.5, 0.25])
    hs = np.convolve(h.astype(float), k, mode="same")
    peaks = []
    for i in range(1, len(hs) - 1):
        if hs[i] >= hs[i - 1] and hs[i] >= hs[i + 1] and hs[i] > 0.12 * hs.max():
            peaks.append((edges[i] + edges[i + 1]) / 2.0)
    # 合并过近的峰，按高度保留前 max_peaks 个，再按位置排序返回
    merged = []
    for p in peaks:
        if merged and abs(p - merged[-1]) < 2 * bin_w:
            merged[-1] = (merged[-1] + p) / 2.0
        else:
            merged.append(p)

    def _height(p):
        j = int(np.clip(round(p / bin_w), 0, len(hs) - 1))
        return hs[j]

    top = sorted(merged, key=_height, reverse=True)[:max_peaks]
    return sorted(top), hs


def consensus(peak_lists, tol=0.08):
    """把同一节点下多个物种对的峰聚成共识峰；support_pairs=有多少个物种对支撑该峰"""
    entries = [(p, i) for i, lst in enumerate(peak_lists) for p in lst]
    if not entries:
        return []
    entries.sort()
    groups = []
    for p, i in entries:
        if groups and abs(p - np.mean([x[0] for x in groups[-1]])) <= tol:
            groups[-1].append((p, i))
        else:
            groups.append([(p, i)])
    out = [{"peak": float(np.mean([x[0] for x in g])),
            "support_pairs": len({x[1] for x in g})} for g in groups]
    return sorted(out, key=lambda d: -d["support_pairs"])


# ---------------------------------------------------------------- 主流程
def main():
    ap = argparse.ArgumentParser(description="WGDI Ks/共线性 -> 树节点加倍事件证据")
    ap.add_argument("--tree", required=True)
    ap.add_argument("--wgdi-dir", required=True)
    ap.add_argument("--outdir", default="dup_nodes")
    ap.add_argument("--ks-col", type=int, default=None, help="Ks 所在列（1-based），默认自动识别")
    ap.add_argument("--ks-max", type=float, default=5.0, help="Ks 作图上限（默认5.0）")
    ap.add_argument("--bin", type=float, default=0.05, help="直方图 bin 宽")
    ap.add_argument("--peak-tol", type=float, default=0.08, help="同一峰的容差")
    ap.add_argument("--min-genes", type=int, default=20, help="少于该基因对数的分布不出峰")
    args = ap.parse_args()

    os.makedirs(args.outdir, exist_ok=True)
    root = tl.parse_newick(open(args.tree, encoding="utf-8").read())
    ids, supports = build_node_index(root)
    paths = ancestor_map(root, ids)

    # 节点深度（用于判断 A==B 等）
    node_leaves = {}
    for nd in root.nodes():
        if not nd.is_leaf():
            node_leaves[ids[id(nd)]] = sorted(l.name for l in nd.leaves())

    has_leaf = lambda s: any(l.name == s for l in root.leaves())

    ks_files = sorted(glob.glob(os.path.join(args.wgdi_dir, "**", "*.ks"), recursive=True))
    col_files = sorted(glob.glob(os.path.join(args.wgdi_dir, "**", "*.collinearity"), recursive=True))
    if not ks_files:
        sys.exit(f"[错误] {args.wgdi_dir} 下没有 *.ks（WGDI -ks 的输出）；先跑完第4步")

    col_stats = {}
    for f in col_files:
        a, b = pair_from_filename(f)
        if a and b:
            col_stats[(a, b)] = parse_collinearity(f)

    rows, pair_data = [], []
    for f in ks_files:
        pair = pair_from_filename(f)
        hdr_pair, arr = parse_ks_file(f, args.ks_max, args.ks_col)
        pair = pair if (pair and all(pair)) else hdr_pair
        if not pair or not all(pair):
            print(f"[跳过] 无法从文件名/表头判断物种对: {os.path.basename(f)}")
            continue
        a, b = pair
        if not has_leaf(a):
            print(f"[跳过] {os.path.basename(f)}: 物种 {a} 不在树里（名字不一致？见 name_map）")
            continue
        if not has_leaf(b):
            print(f"[跳过] {os.path.basename(f)}: 物种 {b} 不在树里")
            continue
        peaks, _ = find_peaks(arr, args.bin, args.ks_max, min_count=args.min_genes)
        blocks, n_pairs = col_stats.get((a, b), (None, None))
        if a == b:
            node, ntype = a, "species(自身比对=该种WGD)"
        else:
            node = mrca(a, b, paths)
            ntype = "internal"
            if node is None:
                node, ntype = "root", "root"
        rows.append({
            "species_pair": f"{a}.{b}", "a": a, "b": b, "node": node, "node_type": ntype,
            "n_ks": int(len(arr)), "ks_median": float(np.median(arr)) if len(arr) else np.nan,
            "ks_p25": float(np.percentile(arr, 25)) if len(arr) else np.nan,
            "ks_p75": float(np.percentile(arr, 75)) if len(arr) else np.nan,
            "n_blocks": blocks, "n_gene_pairs_collinearity": n_pairs,
            "peaks": ",".join(f"{p:.2f}" for p in peaks),
        })
        if len(arr):
            pair_data.append({
                "pair": f"{a}.{b}", "a": a, "b": b, "node": node, "node_type": ntype,
                "vals": arr, "peaks": peaks, "n": len(arr),
            })

    if not rows:
        sys.exit("[错误] 没有可用的 Ks 结果")
    pair_df = pd.DataFrame(rows).sort_values(["node", "species_pair"])
    pair_df.to_csv(os.path.join(args.outdir, "ks_by_pair.tsv"), sep="\t", index=False)

    # 按节点汇总
    by_node = defaultdict(list)
    for r in pair_data:
        by_node[r["node"]].append(r)

    node_rows = []
    for node, items in sorted(by_node.items(), key=lambda kv: kv[0]):
        # 自身比对(A.A) != 节点共有峰证据：单独标成该物种自己的 WGD
        cross = [x for x in items if x["a"] != x["b"]]
        if cross:
            cons = consensus([x["peaks"] for x in cross if x["peaks"]], args.peak_tol)
            n_support = max((c["support_pairs"] for c in cons), default=0)
            if len(cross) >= 2 and n_support >= 2:
                conf = "strong"
            elif cons:
                conf = "medium(单对/单峰)"
            else:
                conf = "weak(数据不足)"
        else:
            cons = consensus([x["peaks"] for x in items if x["peaks"]], args.peak_tol)
            n_support = 0
            conf = "species-only(该种自身WGD)"
        scope = ",".join(node_leaves.get(node, [node])) if node in node_leaves else node
        node_rows.append({
            "node": node,
            "node_type": items[0]["node_type"],
            "support_value": supports.get(node, ""),
            "descendant_species": scope,
            "n_species_pairs": len(cross),
            "species_pairs": ",".join(x["pair"] for x in cross),
            "consensus_peaks_Ks": ";".join(f"{c['peak']:.2f}" for c in cons),
            "peak_support_pairs": ";".join(str(c["support_pairs"]) for c in cons),
            "max_peak_support": n_support,
            "total_ks_points": int(sum(x["n"] for x in items)),
            "confidence": conf,
        })
    def _strength(c):
        if c.startswith("strong"):
            return 3
        if c.startswith("medium"):
            return 2
        if c.startswith("weak"):
            return 1
        return 0  # species-only 放最后（末端独立WGD，不是节点事件）

    node_df = pd.DataFrame(node_rows)
    node_df["_s"] = node_df["confidence"].map(_strength)
    node_df = node_df.sort_values(["_s", "max_peak_support"], ascending=[False, False]).drop(columns="_s")
    node_df.to_csv(os.path.join(args.outdir, "node_duplication_evidence.tsv"), sep="\t", index=False)

    # 标注树
    labels = {}
    for r in node_rows:
        if r["consensus_peaks_Ks"] and r["node_type"] != "species(自身比对=该种WGD)":
            lab = f"{r['node']}|Ks:{r['consensus_peaks_Ks'].replace(';','/')}|{r['confidence'].split('(')[0]}"
            if r["support_value"]:
                lab += f"|sup:{r['support_value']}"
            labels[r["node"]] = lab
    def relabel(nd):
        for x in nd.nodes():
            if not x.is_leaf() and ids.get(id(x)) in labels:
                x.name = labels[ids[id(x)]]
    relabel(root)
    with open(os.path.join(args.outdir, "annotated_tree.nwk"), "w", encoding="utf-8") as fh:
        fh.write(tl.to_newick(root, with_lengths=True, internal_labels=True) + "\n")

    # 画 Ks 分布
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        nodes = [n for n in by_node if any(x["a"] != x["b"] for x in by_node[n])] or list(by_node)
        n = len(nodes)
        cols = min(3, n)
        rws = int(np.ceil(n / cols))
        fig, axes = plt.subplots(rws, cols, figsize=(4.2 * cols, 3.0 * rws), squeeze=False)
        for i, node in enumerate(nodes):
            ax = axes[i // cols][i % cols]
            cross = [x for x in by_node[node] if x["a"] != x["b"]]
            if not cross:
                cross = by_node[node]
            for x in cross:
                ax.hist(np.clip(x["vals"], 0, args.ks_max), bins=np.arange(0, args.ks_max + args.bin, args.bin),
                        histtype="step", lw=1.0, alpha=0.75, label=x["pair"])
            cons = [c for c in consensus([x["peaks"] for x in cross], args.peak_tol)]
            for c in cons:
                if c["support_pairs"] >= 2:
                    ax.axvline(c["peak"], color="crimson", ls="--", lw=1.0, alpha=0.8)
            scope = node_leaves.get(node, [node])
            scope_short = ",".join(scope) if len(",".join(scope)) <= 42 else ",".join(scope)[:39] + "..."
            ax.set_title(f"{node}: {scope_short} (n={len(cross)} pairs)", fontsize=8)
            ax.set_xlabel("Ks", fontsize=8)
            ax.tick_params(labelsize=7)
            if len(cross) <= 6:
                ax.legend(fontsize=6, frameon=False)
        for j in range(n, rws * cols):
            axes[j // cols][j % cols].axis("off")
        fig.tight_layout()
        fig.savefig(os.path.join(args.outdir, "ks_distribution_by_node.png"), dpi=200, bbox_inches="tight")
        plt.close(fig)
    except Exception as e:
        print(f"[警告] 作图失败: {e}")

    # 报告
    md = ["# 第6步 · 加倍事件节点证据表\n",
          f"树文件: `{args.tree}`　WGDI 目录: `{args.wgdi_dir}`　"
          f"Ks 点数: {sum(r['n_ks'] for r in rows)}　物种对: {len(rows)}\n"]
    md.append("## 事件节点候选（按证据强度排序）\n")
    md.append("| 节点 | 类型 | 树支持值 | 下游物种 | 物种对数 | 共识峰(Ks) | 峰支持对数 | 置信 |")
    md.append("|---|---|---|---|---|---|---|---|")
    for r in node_rows:
        md.append(f"| {r['node']} | {r['node_type']} | {r['support_value'] or '-'} | {r['descendant_species']} | "
                  f"{r['n_species_pairs']} | {r['consensus_peaks_Ks'] or '-'} | "
                  f"{r['peak_support_pairs'] or '-'} | {r['confidence']} |")
    md.append("""
## 怎么用这张表

1. **先看 `annotated_tree.nwk`**：导入 iTOL / FigTree，节点标签已写成 `节点名|Ks:1.05/0.42|strong`。
2. **strong** 节点 = 多个物种对在同一 Ks 位置都有峰 → 该节点附近大概率有一次重复事件，可拿去和文献对。
3. **medium** = 只有单对证据，可能只是“这一对共有的一次重复”，也可能是采样不足，别急着定节点。
4. **species-only** = 该物种自身比对的峰（末端分支上的独立 WGD），和节点事件要分开讲。
5. 逐个核对文献：确认该科/该属报道过几次加倍、分别在哪一枝、Ks 大致多少（**注意不同论文的 Ks 不可直接比**）。

## 人工核查清单（请逐行填写）

| 节点 | 我算出的共识峰 | 文献报道的事件 | 文献中的节点位置 | 是否一致 | 备注/出处 |
|---|---|---|---|---|---|
""" + "\n".join(f"| {r['node']} | {r['consensus_peaks_Ks'] or '-'} |  |  |  |  |" for r in node_rows) + """

## 判读注意（踩坑点）

- **Ks 绝对值不可跨基因集/跨论文直接比较**：基因集、过滤阈值、物种代表不同，峰位置会整体漂移 0.1~0.3。要比就统一基因集重算。
- **峰不是事件本身**：Ks 峰是“同义替换累积”，同一个 WGD 会因基因丢失/选择产生多个小峰；别把每个小峰都当成一次加倍。
- **低 Ks 区（<0.1）多为旁系同源基因对/小规模串联重复**，容易冒充 WGD，务必看共线性块支撑（`n_blocks` 列）。
- **节点定错多半来自树本身**：先确认 Step5 的树在关键分支上支持度够（UFBoot ≥ 95），否则节点归属会被推翻。
- 若某节点只有 1~2 个物种对且 Ks 点数 < 50，本表给 medium/weak，不要当结论用。
""")
    with open(os.path.join(args.outdir, "duplication_report.md"), "w", encoding="utf-8") as fh:
        fh.write("\n".join(md))

    print(f"[完成] 物种对证据: {os.path.join(args.outdir, 'ks_by_pair.tsv')}")
    print(f"[完成] 节点证据:   {os.path.join(args.outdir, 'node_duplication_evidence.tsv')}")
    print(f"[完成] 报告:       {os.path.join(args.outdir, 'duplication_report.md')}")
    strong = [r for r in node_rows if r["confidence"] == "strong"]
    if strong:
        print("[提示] strong 节点: " + ", ".join(f"{r['node']}(Ks:{r['consensus_peaks_Ks']})" for r in strong))


if __name__ == "__main__":
    main()
