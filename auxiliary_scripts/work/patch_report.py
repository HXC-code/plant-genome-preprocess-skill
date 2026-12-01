# -*- coding: utf-8 -*-
"""Patch the report after file-size confirmation."""
PATH = r"D:\lab-task\07_REPORTS\annotation_gap_pilot20_20261123.md"

REPLACEMENTS = [
    ("必须下 Zenodo 自带 assembly（315 MB）",
     "必须下 Zenodo 自带 assembly（301 MB / 或 299.5 MB 的 masked 版）"),
    ("`05.ANO.zip`（258 MB，已在下载）",
     "`05.ANO.zip`（246.6 MB，已在下载）"),
    ("CDS 可由本地基因组 + GFF 用 gffread 抽取（无需 2.1 GB 的 Zenodo genome）",
     "CDS 需从 `Sfla_v1.transcripts.fa`（75.8 MB）或本地基因组 + GFF 抽取（本机没装 gffread，要先装，或写脚本按 CDS 相位截取）；无需 2.1 GB 的 Zenodo genome"),
    ("`05.ANO.zip`（258 MB）", "`05.ANO.zip`（246.6 MB）"),
]


def main():
    text = open(PATH, encoding="utf-8").read()
    for old, new in REPLACEMENTS:
        if old not in text:
            print("MISS:", old[:40])
        text = text.replace(old, new)
    open(PATH, "w", encoding="utf-8").write(text)
    print("patched")


if __name__ == "__main__":
    main()
