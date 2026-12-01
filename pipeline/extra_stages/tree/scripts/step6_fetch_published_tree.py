#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
step6_fetch_published_tree.py —— 抓“已发表的系统发育关系”作为比对参照（OpenTree 合成树）

用途：第6步需要“查找所分析物种的系统发育树”。文献树最好从论文 Supplementary/TreeBASE
手工取，但在你还没读完文献时，先用 OpenTree of Life 的合成树占位，能立刻做一次
step6_tree_compare 的 sanity check（看自己的树有没有明显反拓扑的地方）。

⚠ 这是“多来源合成树”，不等于某篇论文的结论；正式结论仍以最新、影响力高的论文为准。

用法：
  python3 step6_fetch_published_tree.py --species "Arabidopsis thaliana" "Brassica napus" ...
  # 或给一个每行一个拉丁名的文件
  python3 step6_fetch_published_tree.py --names species_names.txt --outdir 05_tree/compare

输出：
  published_tree.nwk     OpenTree 诱导子树（Newick，叶名=拉丁名）
  name_match.tsv         拉丁名 -> ott_id / 匹配质量（低分要么改名，要么手工处理）
"""
from __future__ import annotations

import argparse
import json
import os
import sys
import urllib.request


API = "https://api.opentreeoflife.org/v3"


def post(path, payload):
    """POST JSON；urllib 失败时（部分网络代理会拦）退回 curl"""
    body = json.dumps(payload)
    try:
        req = urllib.request.Request(
            API + path, data=body.encode(),
            headers={"Content-Type": "application/json", "User-Agent": "curl/8"},
        )
        with urllib.request.urlopen(req, timeout=60) as r:
            return json.loads(r.read().decode())
    except Exception as e:
        import shutil, subprocess, tempfile
        if shutil.which("curl"):
            with tempfile.NamedTemporaryFile("w", suffix=".json", delete=False) as f:
                f.write(body)
                tmp = f.name
            try:
                out = subprocess.run(
                    ["curl", "-sS", "-X", "POST", API + path,
                     "-H", "Content-Type: application/json", "-d", "@" + tmp],
                    capture_output=True, timeout=120, check=True).stdout
                return json.loads(out.decode())
            finally:
                os.unlink(tmp)
        raise


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--species", nargs="*", default=[], help="拉丁名，可多个")
    ap.add_argument("--names", default="", help="每行一个拉丁名的文件")
    ap.add_argument("--outdir", default="05_tree/compare")
    ap.add_argument("--label-with-id", action="store_true",
                    help="叶名带上 ott id（默认只取拉丁名，便于与自己的物种代码对照）")
    args = ap.parse_args()

    names = list(args.species)
    if args.names:
        with open(args.names, encoding="utf-8") as fh:
            names += [l.strip() for l in fh if l.strip() and not l.startswith("#")]
    if len(names) < 3:
        sys.exit("[错误] 至少给 3 个物种名（拉丁名，属名+种加词）")

    print(f"[1/3] 名称解析（TNRS）: {len(names)} 个")
    res = post("/tnrs/match_names", {"names": names})
    rows, ott_ids = [], []
    for item in res.get("results", []):
        q = item.get("name", "")
        best = (item.get("matches") or [{}])[0]
        ott = best.get("taxon", {}).get("ott_id")
        score = best.get("score", 0)
        matched = best.get("taxon", {}).get("name", "")
        rows.append((q, matched, ott, score))
        if ott:
            ott_ids.append(ott)
    for q, m, o, s in rows:
        flag = "" if s >= 0.9 else "  <-- 低分，请人工确认"
        print(f"   {q:28s} -> {m:28s} ott={o} score={s}{flag}")
    if len(ott_ids) < 3:
        sys.exit("[错误] 有效 ott_id 不足 3 个，检查拉丁名写法")

    print("[2/3] 拉取诱导子树")
    payload = {"ott_ids": ott_ids,
               "label_format": "name_and_id" if args.label_with_id else "name"}
    tree = post("/tree_of_life/induced_subtree", payload)
    nwk = tree.get("newick", "")
    if not nwk:
        sys.exit("[错误] 未返回 newick")
    os.makedirs(args.outdir, exist_ok=True)
    out_nwk = os.path.join(args.outdir, "published_tree.nwk")
    with open(out_nwk, "w", encoding="utf-8") as fh:
        fh.write(nwk.strip() + "\n")

    print("[3/3] 写对照表")
    with open(os.path.join(args.outdir, "name_match.tsv"), "w", encoding="utf-8") as fh:
        fh.write("# 查询名\t匹配名\tott_id\tscore\n")
        for r in rows:
            fh.write("\t".join(str(x) for x in r) + "\n")

    print(f"[完成] {out_nwk}")
    print("接下来（OpenTree 叶名是 Arabidopsis_thaliana 这种写法，需填名字对照表）:")
    print(f"  python3 step6_tree_compare.py --own 05_tree/tree_final.nwk "
          f"--ref {out_nwk} --name-map {args.outdir}/name_map.tsv "
          f"--outdir {args.outdir}")


if __name__ == "__main__":
    main()
