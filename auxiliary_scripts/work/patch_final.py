# -*- coding: utf-8 -*-
"""Final report/table update: Amo + Ohe both installed and pipeline-ready."""
import csv
import re

MD = r"D:\lab-task\07_REPORTS\annotation_gap_pilot20_20261123.md"
TSV = r"D:\lab-task\01_DATA_DOWNLOAD\resources\annotation_gap_pilot20_20261123.tsv"

REPLACEMENTS = [
    ("| 本机现在就能下、且已验证同组装 | 1（191 已入库） | Zenodo 直连可下 |",
     "| 已补全并入库（QC 通过） | 2（191、3304） | Zenodo 成员级下载，ready=yes |"),
    ("| 本机可下，但需补配套基因组 | 3（2718 需 301 MB、5361 需 2,003.8 MB、3304 需 246.6 MB 包） | 注释已在手，差同版本基因组这最后一步 |",
     "| 本机可下，但需补配套基因组 | 2（2718 需 301 MB、5361 需 2,003.8 MB） | 注释已在手，差同版本基因组这最后一步 |"),
    ("换算成比例：**20 个样本里 10 个（50%）存在公开注释来源，其中 4 个（20%）本机可直接取回**。",
     "换算成比例：**20 个样本里 10 个（50%）存在公开注释来源，其中 2 个（10%）已真正补齐并跑通管线，另有 2 个只差配套基因组**。"),
    ("| 1 | 191 | Ammopiptanthus mongolicus | braker_needed | **可补全** |",
     "| 1 | 191 | Ammopiptanthus mongolicus | braker_needed | **已补全（入库+QC）** |"),
    ("| 4 | 3304 | Ormosia henryi | braker_needed | **可补（成员级取包，约 205 MB）** |",
     "| 4 | 3304 | Ormosia henryi | braker_needed | **已补全（入库+QC）** |"),
    ("   - 5361：注释已下完但版本不符，需 2,003.8 MB 配套 genome 才能入库（或先下 transcripts.fa 复核）；",
     "   - 5361：注释已下完但版本不符，需 2,003.8 MB 配套 genome 才能入库（或先下 transcripts.fa 复核）；"),
    ("   做完后 complete 会到 110 + 4 = 114。",
     "   目前 complete 已到 112（191、3304 两个落地）；2718 再补 301 MB 基因组即可到 113。"),
]

ALT_SECTION_ADD = """
- **落地结果**：`alt_assembly/3304_Ormosia_henryi.{genome,gff3,cds,pep}` 已就位，manifest 写明 `assembly_match=yes`、`seqid_overlap=100.0% (327/327)`、`genes=39,017`、`CDS=PEP=39,017`；`run --species 3304` 一次通过：**genes=37,017、seqs=12、ready=yes、failures=0**（39,017 经“一基因一代表转录本”过滤后 37,017），索引增加到 113 条，validate 中 Ohe 为 PASS。
"""


def patch_md():
    text = open(MD, encoding="utf-8").read()
    for old, new in REPLACEMENTS:
        if old not in text:
            print("MISS:", old[:40])
        text = text.replace(old, new)

    anchor = "- 结论：Ormosia 属于「可补」，代价是 4 个成员约 205 MB；比原计划的 1.27 GB 省 80%。"
    if anchor in text:
        text = text.replace(anchor, anchor + ALT_SECTION_ADD)
    else:
        print("anchor missing")

    open(MD, "w", encoding="utf-8").write(text)
    print("md patched")


def patch_tsv():
    with open(TSV, "r", encoding="utf-8", newline="") as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
        fields = list(rows[0].keys())
    for row in rows:
        if row["show_id"] == "3304":
            row.update({
                "verdict": "已补全（入库+QC 通过）",
                "access_now": "已入库 alt_assembly/，ready=yes",
                "next_action": "无（已完成）；旧 figshare 注释保留但不再使用",
            })
    with open(TSV, "w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    print("tsv patched")


if __name__ == "__main__":
    patch_md()
    patch_tsv()
