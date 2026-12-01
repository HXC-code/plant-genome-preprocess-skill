# -*- coding: utf-8 -*-
"""Correct the Ormosia file list in the resource inventory table."""
MD = r"D:\lab-task\07_REPORTS\annotation_gap_pilot20_20261123.md"

OLD = """### Zenodo 18093271 / 18417028 —— Ormosia henryi

| 文件 | 大小 | 角色 |
|---|---|---|
| `05.ANO.zip` | 246.6 MB | 注释包（正在下，已 16%）——优先赌它带基因组 |
| `01.Annotation.zip` | 1269.9 MB | 完整注释包（约 45–90 分钟，视带宽） |"""

NEW = """### Zenodo 18093271 / 18417028 —— Ormosia henryi（整包不值得下，按成员取）

| 包 | 实测内容 | 结论 |
|---|---|---|
| `05.ANO.zip` 246.6 MB | 只有 NR/Swissprot/KEGG/GO/Interpro 功能注释 + RepeatMasker/TRF 重复序列 | 无基因模型、无基因组，**已弃** |
| `01.Annotation.zip` 1,269.9 MB | 完整注释 + TE 屏蔽基因组 | 只取 4 个成员即可（下） |

需要取的成员（压缩 / 解压 MB）：

| 成员 | 压缩 | 解压 | 角色 |
|---|---|---|---|
| `02.gene_prediction/EVM.final.gene.gff3` | 5.5 | 45.4 | 结构注释（39,017 基因）✔ 已取回 |
| `…EVM.final.gene.gff3.cds` | 16.2 | 55.9 | CDS（在下） |
| `…EVM.final.gene.gff3.pep` | 9.8 | 19.5 | PEP（待取） |
| `01.repeat_finding/TE.masked.repeat.fa_rm.fa.gz` | 172.7 | 176.3 | N 屏蔽基因组（在下） |
"""

text = open(MD, encoding="utf-8").read()
if OLD in text:
    text = text.replace(OLD, NEW)
    open(MD, "w", encoding="utf-8").write(text)
    print("ok")
else:
    print("block not found")
