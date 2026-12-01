# -*- coding: utf-8 -*-
"""Fix the wording of the summary table row after the Sophora verdict change."""
PATH = r"D:\lab-task\07_REPORTS\annotation_gap_pilot20_20261123.md"
OLD = "| 本机可下，但需补配套基因组/派生 CDS | 3（2718、5361、3304） | 注释已在手或在下，差最后一步 |"
NEW = "| 本机可下，但需补配套基因组 | 3（2718 需 301 MB、5361 需 2,003.8 MB、3304 需 246.6 MB 包） | 注释已在手，差同版本基因组这最后一步 |"

text = open(PATH, encoding="utf-8").read()
if OLD in text:
    text = text.replace(OLD, NEW)
    open(PATH, "w", encoding="utf-8").write(text)
    print("ok")
else:
    print("not found")
