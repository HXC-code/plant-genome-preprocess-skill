# -*- coding: utf-8 -*-
"""Correct the Sophora verdict after the CDS/PEP consistency test."""
import csv

TSV = r"D:\lab-task\01_DATA_DOWNLOAD\resources\annotation_gap_pilot20_20261123.tsv"
MD = r"D:\lab-task\07_REPORTS\annotation_gap_pilot20_20261123.md"

NEW_ROW = {
    "verdict": "有条件可补（需配套基因组）",
    "source_detail": ("Sfla_v1.cdna.gff3(67.9MB)+proteins(24.9MB) 已下完；1,215 个 seqid 全部能按长度映射到本地组装"
                      "（Chr1-9→CM061062-70，scaffold→JAUPTC）；但用本地基因组重建 CDS 后与 PEP 精确一致率仅 57.8%"
                      "（34,946/60,485），失败基因换其余 isoform 也全部对不上，且不存在 ID 错位 → 注释与 GCA_030762895.1 不是同一版本"),
    "access_now": "gff/pep 已在本机；配套 genome `Sfla_v1.chromosomes.fa` 2,003.8 MB 未下（当前链路约 11 小时）",
    "next_action": "要么夜间/换网下 2,003.8 MB 配套 genome 做整包；要么先下 transcripts.fa(75.8MB) 复核 CDS 是否与 PEP 自洽；不要把当前 GFF 硬装进 GCA_030762895.1",
}

OLD_BLOCK = """### 5361 Sophora flavescens —— 注释在下，大概率不用下 2.1 GB 基因组

- 来源：Zenodo record 7750935；gff3（71 MB，纯文本）与 proteins（26 MB）在下载队列里。
- GFF 是 MAKER 注释，seqid 为 `Chr1…Chr11` + `scaffold_0011…`；本地 `GCA_030762895.1`（ZD_Sfla_1.0）是 `CM061062–CM061070`（9 条染色体）+ `JAUPTC…scaffold_0010…`。
- **scaffold 命名完全同构**（都是 `scaffold_00NN`），说明是同一套 ZD Sfla_1.0 组装，只是染色体被改名。等 gff 下完按长度做 Chr→CM 映射即可；CDS 需从 `Sfla_v1.transcripts.fa`（75.8 MB）或本地基因组 + GFF 抽取（本机没装 gffread，要先装，或写脚本按 CDS 相位截取）；无需 2.1 GB 的 Zenodo genome。"""

NEW_BLOCK = """### 5361 Sophora flavescens —— 注释下完了，但和本地组装不是同一版本（结论反转）

- 来源：Zenodo record 7750935；`Sfla_v1.cdna.gff3`（71.2 MB）与 `Sfla_v1.proteins.fa`（24.9 MB）均已下完。
- 映射：1,215 个 seqid **全部**能对到本地组装 —— Chr1–9 → CM061062–70（长度差 12–330 kb），`scaffold_N` → `JAUPTC01+补零`（按长度匹配，3% 容差）。
- 但一致性测试不过关：用本地基因组重建 CDS（坐标排序 + 首段相位裁剪）后，与 PEP 的**精确蛋白一致率只有 57.8%（34,946/60,485）**。失败的 25,539 个基因里几乎全是多转录本基因，逐个换 isoform 重算**没有一个能对上**；把推导蛋白拿去 PEP 全集中做存在性比对，也**找不到任何 ID 错位**。
- 判定：这不是排序算法问题，而是 **Zenodo 的 GFF/PEP 与本地 `GCA_030762895.1` 来自不同组装版本**（Chr1 就差 0.33 Mb）。同一份注释必须在它自己的基因组上才自洽。
- 因此：要么下 `Sfla_v1.chromosomes.fa`（2,003.8 MB，当前链路约 11 小时）做整包；要么先下 `Sfla_v1.transcripts.fa`（75.8 MB）复核 CDS 与 PEP 是否自洽（如果自洽，说明只是基因组版本差异，仍要配套 genome）。**不要把当前 GFF 硬装进 GCA_030762895.1**。"""


def patch_tsv():
    with open(TSV, "r", encoding="utf-8", newline="") as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
        fields = list(rows[0].keys())
    for row in rows:
        if row["show_id"] == "5361":
            row.update(NEW_ROW)
    with open(TSV, "w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    print("tsv patched")


def patch_md():
    text = open(MD, encoding="utf-8").read()
    if OLD_BLOCK not in text:
        print("MD block not found")
        return
    text = text.replace(OLD_BLOCK, NEW_BLOCK)
    text = text.replace(
        "| 5361 | Sophora flavescens | braker_needed | **可补（CDS 需派生）** |",
        "| 5361 | Sophora flavescens | braker_needed | **有条件可补（需配套基因组）** |",
    )
    text = text.replace(
        "   - 5361：gff 下完 → Chr→CM 长度映射 → gffread 抽 CDS → 入库；",
        "   - 5361：注释已下完但版本不符，需 2,003.8 MB 配套 genome 才能入库（或先下 transcripts.fa 复核）；",
    )
    open(MD, "w", encoding="utf-8").write(text)
    print("md patched")


if __name__ == "__main__":
    patch_tsv()
    patch_md()
