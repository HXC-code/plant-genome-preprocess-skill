#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
step6_tree_compare.py —— 第 6 步(前半)：把自己建的树种与文献/数据库树做定量比对

比对指标（都不是“看着像不像”，而是可复算的数字）：
  1) nRF            标准化 Robinson-Foulds 距离（0=拓扑完全一致，1=毫无共同分裂）
                    只统计“非平凡分裂”，因此两棵树定根方式不同也不影响结果
  2) 共享分裂比例     shared / union
  3) 三元组一致性     (A,B,C) 三个物种谁俩更近，两棵树是否一致；对“单点拓扑错误”最敏感
  4) 每物种姐妹群比对  每个物种的姊妹群物种集合是否相同 -> 直接指出分歧发生在哪

也输出 tanglegram（两棵树连线图），分歧一次看全。

用法：
  # 0) 先生成名字对照模板（物名写法不一致时必须填；两列任一方向都能被识别）
  python3 step6_tree_compare.py --own tree_final.nwk --write-name-template compare/name_map.tsv

  # 1) 挂上文献树比对（可给多个：--ref a.nwk --ref b.nwk，或 --ref 一个目录）
  python3 step6_tree_compare.py --own tree_final.nwk --ref 文献树.nwk \
      --name-map compare/name_map.tsv --outdir compare

说明：文献树一般从论文 Supplementary / TreeBASE / iTOL 导出为 Newick；
      若只给了图片，需要手工读拓扑后写成 Newick（或在图上人工核对，本脚本给不了分）。
"""
from __future__ import annotations

import argparse
import glob
import os
import re
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import tree_lib as tl


# ---------------------------------------------------------------- 工具
def norm(s: str) -> str:
    """物种名归一化：去 ott id 后缀、去所有非字母数字、小写。
    'A. thaliana' / 'A_thaliana' / 'Arabidopsis_thaliana_ott309263' 都能对上"""
    s = re.sub(r"_?ott\d+$", "", s)
    return re.sub(r"[^0-9a-zA-Z]", "", s).lower()


def read_name_map(path):
    """返回 (our->ref, ref->our) 两个字典，两种书写方向都支持"""
    fwd, rev = {}, {}
    if not path:
        return fwd, rev
    with open(path, encoding="utf-8") as fh:
        for ln in fh:
            if ln.startswith("#") or not ln.strip():
                continue
            parts = ln.rstrip("\n").split("\t")
            if len(parts) < 2:
                parts = ln.split()
            if len(parts) < 2:
                continue
            a, b = parts[0].strip(), parts[1].strip()
            if a and b:
                fwd[a] = b
                rev[b] = a
    return fwd, rev


def read_tree(path):
    txt = open(path, encoding="utf-8", errors="replace").read()
    # 若文件里有多条（每行一棵），取第一条
    if txt.count(";") > 1 and "\n" in txt.strip():
        firstline = next(l for l in txt.splitlines() if ";" in l)
        txt = firstline
    return tl.parse_newick(txt)


def _layout_aligned(root):
    """拓扑布局：内部节点 x=深度层；所有叶强制对齐到同一 x=maxd（矩形分支图），y=叶序"""
    dy = {id(l): float(i) for i, l in enumerate(root.leaves())}
    depth = {id(root): 0}
    stack = [root]
    while stack:  # 前序定深度
        n = stack.pop()
        for c in n.children:
            depth[id(c)] = depth[id(n)] + 1
            stack.append(c)
    maxd = max(depth.values()) if depth else 0
    for l in root.leaves():  # 叶端对齐
        depth[id(l)] = maxd
    for n in tl.postorder(root):  # 后序定 y=子节点均值
        if n.children:
            dy[id(n)] = sum(dy[id(c)] for c in n.children) / len(n.children)
    return {id(n): (depth[id(n)], dy[id(n)]) for n in root.nodes()}, maxd, [l.name for l in root.leaves()]


def draw_tanglegram(own, ref, order_ref, agree_map, out_png, title=""):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    n = len(order_ref)
    h = max(4.0, 0.34 * n)
    fig, ax = plt.subplots(figsize=(10, h))

    pos_o, maxd_o, names_o = _layout_aligned(own)
    tl.rotate_by_order(ref, {name: i for i, name in enumerate(order_ref)})
    pos_r, maxd_r, names_r = _layout_aligned(ref)

    GAP = 5.0  # 中间连线通道宽度（单位=一层分支）

    def xr(depth):  # 右树镜像：叶尖朝中间，根在最右
        return maxd_o + GAP + (maxd_r - depth)

    def draw(tree, pos, mirror):
        for nd in tree.nodes():
            if not nd.children:
                continue
            d, y = pos[id(nd)]
            x = xr(d) if mirror else d
            ys = [pos[id(c)][1] for c in nd.children]
            ax.plot([x, x], [min(ys), max(ys)], lw=1.3, color="0.20", zorder=2)
            for c in nd.children:
                cd, cy = pos[id(c)]
                cx = xr(cd) if mirror else cd
                ax.plot([min(x, cx), max(x, cx)], [cy, cy], lw=1.3, color="0.20", zorder=2)

    draw(own, pos_o, False)
    draw(ref, pos_r, True)

    y_o = {nm: i for i, nm in enumerate(names_o)}
    y_r = {nm: i for i, nm in enumerate(names_r)}
    tip_o, tip_r = maxd_o, xr(maxd_r)

    # 连线先画（在标签下层）
    for nm in names_o:
        if nm not in y_r:
            continue
        col = "#2ca02c" if agree_map.get(nm, True) else "#d62728"
        ax.plot([tip_o, tip_r], [y_o[nm], y_r[nm]], color=col, lw=1.0, alpha=0.55, zorder=1)

    bbox = dict(facecolor="white", edgecolor="none", alpha=0.85, pad=1.0)
    for nm in names_o:
        ax.text(tip_o + 0.15, y_o[nm], nm, ha="left", va="center", fontsize=8,
                zorder=6, bbox=bbox)
    for nm in names_r:
        ax.text(tip_r - 0.15, y_r[nm], nm, ha="right", va="center", fontsize=8,
                zorder=6, bbox=bbox)

    ax.set_xlim(-0.6, xr(0) + 0.8)  # 右界需包含右树根（x=xr(0)）
    ax.set_ylim(-0.8, n - 0.2)
    ax.axis("off")
    if title:
        fig.suptitle(title, fontsize=10)
    fig.tight_layout()
    os.makedirs(os.path.dirname(os.path.abspath(out_png)), exist_ok=True)
    fig.savefig(out_png, dpi=200, bbox_inches="tight")
    plt.close(fig)


def main():
    ap = argparse.ArgumentParser(description="自己建的树 vs 文献树 定量比对")
    ap.add_argument("--own", required=True, help="自己生成的树（Step5 输出）")
    ap.add_argument("--ref", action="append", default=[],
                    help="文献/数据库树 newick；可重复给多个，也可给目录")
    ap.add_argument("--name-map", default="", help="名字对照表 TSV: 我们的名字 <TAB> 文献里的名字")
    ap.add_argument("--write-name-template", default="",
                    help="只输出一份名字对照模板后退出（填满第2列再跑正式比对）")
    ap.add_argument("--keep", default="",
                    help="只保留这些物种（逗号分隔），可选；比对会自动取交集")
    ap.add_argument("--outdir", default="compare")
    ap.add_argument("--no-plot", action="store_true")
    args = ap.parse_args()

    own = read_tree(args.own)
    own_names = own.leaf_names()

    if args.write_name_template:
        os.makedirs(os.path.dirname(os.path.abspath(args.write_name_template)), exist_ok=True)
        with open(args.write_name_template, "w", encoding="utf-8") as fh:
            fh.write("# 我们的物种名\t文献树里的同一物种名（同名就复制一遍；空行=按归一化自动匹配）\n")
            for nm in own_names:
                fh.write(f"{nm}\t\n")
        print(f"[完成] 名字模板: {args.write_name_template}（共 {len(own_names)} 个物种）")
        return

    if not args.ref:
        print("[提示] 没给 --ref，只做自身拓扑体检（RF 需两棵树）")
    refs = []
    for r in args.ref:
        if os.path.isdir(r):
            refs += sorted(glob.glob(os.path.join(r, "*.nwk")) +
                           glob.glob(os.path.join(r, "*.newick")) +
                           glob.glob(os.path.join(r, "*.tre")))
        else:
            refs.append(r)
    map_fwd, map_rev = read_name_map(args.name_map)
    our_by_norm = {norm(x): x for x in own_names}
    os.makedirs(args.outdir, exist_ok=True)

    rows, md = [], []

    if args.keep:
        keep = {k.strip() for k in args.keep.split(",") if k.strip()}
        own = tl.prune(own, keep)
        own_names = own.leaf_names()

    for refpath in refs:
        refname = os.path.splitext(os.path.basename(refpath))[0]
        ref = read_tree(refpath)

        # --- 名字归一 ---
        ren = {}
        for l in ref.leaves():
            # 三种可能：对照表正向(ref里就是我们的名字)/反向(表里写的是我们的名字)/归一化自动匹配
            if l.name in own_names:
                continue
            if l.name in map_rev:
                ren[l.name] = map_rev[l.name]
            elif l.name in map_fwd and map_fwd[l.name] in own_names:
                ren[l.name] = map_fwd[l.name]
            elif norm(l.name) in our_by_norm:
                ren[l.name] = our_by_norm[norm(l.name)]
        tl.rename_map(ref, ren)

        shared = [x for x in own_names if x in set(ref.leaf_names())]
        missing = [x for x in own_names if x not in shared]
        if len(shared) < 4:
            msg = (f"[跳过] {refname}: 与自身树的共同物种只有 {len(shared)} 个，"
                   f"无法做有意义的比对。请检查 --name-map 或文献树物种名写法。")
            print(msg)
            md.append(f"## {refname}\n\n{msg}\n")
            continue

        own_s = tl.prune(own, shared)
        ref_s = tl.prune(ref, shared)

        stat = tl.rf_distance(own_s, ref_s)
        names1, D1 = tl.leaf_distance_matrix(own_s)
        names2, D2 = tl.leaf_distance_matrix(ref_s)
        if set(names1) != set(names2):
            sys.exit("[错误] 剪枝后两树物种集合不一致，属内部错误")
        if names2 != names1:  # 统一叶序，保证距离矩阵行列对应
            order = [names2.index(n) for n in names1]
            D2 = [[D2[i][j] for j in order] for i in order]
        tri = tl.triplet_agreement(names1, D1, D2)

        sister_rows, disagree = [], []
        for nm in names1:
            so = tl.sister_set(own_s, nm)
            sr = tl.sister_set(ref_s, nm)
            same = so == sr
            if not same:
                disagree.append(nm)
            sister_rows.append((nm, "|".join(sorted(so)), "|".join(sorted(sr)), "OK" if same else "DIFF"))

        out_tsv = os.path.join(args.outdir, f"sister_compare_{refname}.tsv")
        with open(out_tsv, "w", encoding="utf-8") as fh:
            fh.write("species\tour_sister_group\tref_sister_group\tagree\n")
            for r in sister_rows:
                fh.write("\t".join(r) + "\n")

        agree_map = {nm: (nm not in disagree) for nm in names1}
        if not args.no_plot:
            png = os.path.join(args.outdir, f"tanglegram_{refname}.png")
            try:
                draw_tanglegram(own_s, ref_s, names1, agree_map, png,
                                title=f"left={os.path.basename(args.own)}  right={refname}  "
                                      f"nRF={stat['nrf']:.3f}")
            except Exception as e:  # 画图失败不该拖垮比对结果
                import traceback
                print(f"[警告] 画图失败: {e}")
                traceback.print_exc()

        rows.append({
            "ref": refname, "n_taxa": stat["n_taxa"], "rf": stat["rf"],
            "nrf": stat["nrf"], "shared_splits": stat["shared"],
            "splits_own": stat["splits_1"], "splits_ref": stat["splits_2"],
            "splits_overlap": stat["shared_over_union"],
            "triplet_agreement": tri["triplet_agreement"],
            "triplets_tested": tri["triplets_tested"],
            "species_disagree": ";".join(disagree),
            "n_disagree": len(disagree),
        })

        md.append(f"""## 对照树: {refname}

- 共同物种数：{stat['n_taxa']}
- 标准化 RF (nRF)：**{stat['nrf']:.3f}**（0=完全一致，1=无共同分裂）
- 共享非平凡分裂：{stat['shared']} / 自身 {stat['splits_1']}、文献 {stat['splits_2']}
  合并去重后重叠比例：{stat['shared_over_union']:.3f}
- 三元组一致性：**{tri['triplet_agreement']:.3f}**（{tri['triplets_tested']} 个三元组）
- 姐妹群不一致的物种：{('、'.join(disagree) if disagree else '无')}
- 明细：`sister_compare_{refname}.tsv`

![tanglegram](tanglegram_{refname}.png)
""")

    # summary
    if rows:
        import csv
        with open(os.path.join(args.outdir, "summary.tsv"), "w", encoding="utf-8", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()), delimiter="\t")
            w.writeheader()
            w.writerows(rows)
        best = min(rows, key=lambda r: r["nrf"])
        verdict = ("基本一致，可直接沿用文献树的加倍事件节点" if best["nrf"] < 0.10 else
                   "轻微分歧（多见于快速分化支/物种采样不同），关键节点需人工确认" if best["nrf"] < 0.30 else
                   "明显冲突：优先怀疑自身树（基因集/长枝吸引）或文献树版本差异，先查数据别再对文献")
        md.append(f"""## 总体判断

| 对照树 | 共同物种 | nRF | 三元组一致性 | 姐妹群分歧数 |
|---|---|---|---|---|
""" + "\n".join(
            f"| {r['ref']} | {r['n_taxa']} | {r['nrf']:.3f} | {r['triplet_agreement']:.3f} | {r['n_disagree']} |"
            for r in rows) + f"""

- 最接近的对照树：**{best['ref']}**（nRF={best['nrf']:.3f}）
- 结论：{verdict}

判读参考区间（经验值，非硬标准）：
- nRF < 0.10 且三元组一致性 > 0.90 → 拓扑可信
- nRF 0.10~0.30 → 有分歧，通常落在单物种位置/低支持度节点
- nRF > 0.30 → 明显冲突，先自查（SNCOG 覆盖度、长枝吸引、物种代表选取）

> 注意：文献树常把某些物种合并/改名/使用不同栽培种，nRF 偏高不一定是自己错，
> 先看 `sister_compare_*.tsv` 里 DIFF 的物种是不是命名或版本差异。
""")

    with open(os.path.join(args.outdir, "compare_report.md"), "w", encoding="utf-8") as fh:
        fh.write("# 第6步 · 系统发育树比对报告\n\n")
        fh.write("\n".join(md))
    print(f"[完成] 报告: {os.path.join(args.outdir, 'compare_report.md')}")
    if rows:
        print(f"[完成] 汇总: {os.path.join(args.outdir, 'summary.tsv')}")


if __name__ == "__main__":
    main()
