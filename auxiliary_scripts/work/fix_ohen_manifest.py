# -*- coding: utf-8 -*-
"""Fill in the missing source_bytes values in the Ormosia manifest."""
import os

MANIFEST = r"D:\lab-task\DATA\data\downloads\3304_Fabales_Fabaceae(Ormosia henryi)\manual_annotation\3304_Ormosia_henryi.manifest.tsv"
SRC = {
    "3304_Ormosia_henryi.genome.fa.gz": (r"D:\lab-task\work\dl\ohen\TE.masked.genome.fa.gz", "TE.masked.repeat.fa_rm.fa.gz"),
    "3304_Ormosia_henryi.cds.fa.gz": (r"D:\lab-task\work\dl\ohen\EVM.final.gene.cds.fa", "EVM.final.gene.gff3.cds"),
    "3304_Ormosia_henryi.pep.fa.gz": (r"D:\lab-task\work\dl\ohen\EVM.final.gene.pep.fa", "EVM.final.gene.gff3.pep"),
}

lines = open(MANIFEST, encoding="utf-8").read().splitlines()
out = []
for line in lines:
    parts = line.split("\t")
    if len(parts) == 6 and parts[1] in SRC:
        path, source_name = SRC[parts[1]]
        parts[4] = source_name
        parts[5] = str(os.path.getsize(path)) if os.path.exists(path) else "0"
        out.append("\t".join(parts))
    else:
        out.append(line)
open(MANIFEST, "w", encoding="utf-8").write("\n".join(out) + "\n")
print("\n".join(out[-4:]))
