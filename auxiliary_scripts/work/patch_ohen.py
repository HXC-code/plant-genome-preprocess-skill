# -*- coding: utf-8 -*-
"""Rewrite the Ormosia section after inspecting both Zenodo archives."""
import csv
import re

MD = r"D:\lab-task\07_REPORTS\annotation_gap_pilot20_20261123.md"
TSV = r"D:\lab-task\01_DATA_DOWNLOAD\resources\annotation_gap_pilot20_20261123.tsv"

NEW_SECTION = """### 3304 Ormosia henryi —— 注释与基因组都能拿到，但要绕开一个 700 MB 的坑

- 本地 `manual_annotation/` 已有 2026-11-13 从 Figshare 28530701 拿到的 gff3/cds/pep（162 个 CTG 编号 scaffold、90,019 个基因），但 manifest 里写着 `assembly_match=no`、`seqid_overlap=0.0%` —— 它对应的是另一套 scaffold 级组装。
- 当前顶层基因组 `GCA_052324765.1`（8 条序列、2,984.1 Mb）也配不上：Zenodo 注释是 327 个 seqid（Chr01–Chr11 + UnChr），与本地 0 重叠，且 Chr01 363.2 Mb vs 本地最长 CM126125.1 393.5 Mb、Chr03 339.4 vs 319.2 —— 差 20–30 Mb，明显是另一套染色体级组装。
- **两个 Zenodo 包的实测内容**（用 HTTP Range 读 ZIP 中央目录，没有下完）：
  - `05.ANO.zip`（246.6 MB）= 只有功能注释（NR/Swissprot/KEGG/GO/Interpro）与重复序列（RepeatMasker/TRF），**没有任何基因模型、也没有基因组** → 已停在 44.5%，不再下。
  - `01.Annotation.zip`（1,269.9 MB）= 完整注释 + **自带 TE 屏蔽基因组**。真正需要的成员只有 4 个：`EVM.final.gene.gff3`（5.5 MB 压 / 45.4 MB 解）、`.cds`（16.2 / 55.9）、`.pep`（9.8 / 19.5）、`TE.masked.repeat.fa_rm.fa.gz`（172.7 / 176.3）。
- 做法：不整包下载，按成员 Range 取（已写好 `zip_member_resume.py`）。已取回 GFF（47.5 MB、513,818 行、**39,017 基因 / 39,017 mRNA**），CDS 与基因组成员在下载队列里。
- 结论：Ormosia 属于「可补」，代价是 4 个成员约 205 MB；比原计划的 1.27 GB 省 80%。"""


def patch_md():
    text = open(MD, encoding="utf-8").read()
    pattern = re.compile(r"### 3304 Ormosia henryi.*?(?=\n---\n)", re.S)
    if not pattern.search(text):
        print("MD section not found")
        return
    text = pattern.sub(NEW_SECTION, text, count=1)
    text = text.replace(
        "| 3304 | Ormosia henryi | braker_needed | **有条件可补（缺同款基因组）** |",
        "| 3304 | Ormosia henryi | braker_needed | **可补（成员级取包，约 205 MB）** |",
    )
    open(MD, "w", encoding="utf-8").write(text)
    print("md patched")


def patch_tsv():
    with open(TSV, "r", encoding="utf-8", newline="") as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
        fields = list(rows[0].keys())
    for row in rows:
        if row["show_id"] == "3304":
            row.update({
                "source_grade": "A-",
                "source_detail": ("Zenodo 18417028 的 01.Annotation.zip 内含 EVM 注释（39,017 基因）与 TE 屏蔽基因组；"
                                  "本地 GCA_052324765.1 与注释 0 seqid 重叠、Chr01/Chr03 长度差 20–30 Mb，不能用；"
                                  "05.ANO.zip 只有功能注释与重复序列，无基因模型无基因组"),
                "access_now": "本机可下：按 ZIP 成员 Range 取，4 个成员约 205 MB（GFF 已取回，CDS/genome 在下）",
                "verdict": "可补（成员级取包）",
                "next_action": "取回 CDS/PEP/屏蔽基因组 → 校验 gene/CDS/PEP ID 与 seqid → 整包入库（不要把本地 GCA_052324765.1 当配套）",
            })
    with open(TSV, "w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    print("tsv patched")


if __name__ == "__main__":
    patch_md()
    patch_tsv()
