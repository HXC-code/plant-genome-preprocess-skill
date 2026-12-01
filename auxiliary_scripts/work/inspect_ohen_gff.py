# -*- coding: utf-8 -*-
"""Inspect the Ormosia Zenodo GFF and compare its seqids with local genome / figshare GFF."""
import gzip
import os
import re
from collections import Counter

GFF = r"D:\lab-task\work\dl\ohen\EVM.final.gene.gff3"
GENOME = r"D:\lab-task\DATA\data\downloads\3304_Fabales_Fabaceae(Ormosia henryi)\GCA_052324765.1_ASM5232476v1_genomic.fna.gz"
OLD_GFF = r"D:\lab-task\DATA\data\downloads\3304_Fabales_Fabaceae(Ormosia henryi)\manual_annotation\3304_Ormosia_henryi.gff3.gz"

for path in (GENOME, OLD_GFF):
    print(path, "exists" if os.path.exists(path) else "MISSING", os.path.getsize(path) if os.path.exists(path) else "")


def scan_gff(path, max_rows=None):
    types = Counter()
    seqids = Counter()
    genes = set()
    coords = {}
    opener = gzip.open if path.endswith(".gz") else open
    with opener(path, "rt", errors="replace") as handle:
        for index, line in enumerate(handle):
            if line.startswith("#"):
                continue
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 9:
                continue
            types[parts[2]] += 1
            seqids[parts[0]] += 1
            coords[parts[0]] = max(coords.get(parts[0], 0), int(parts[4]))
            if parts[2].lower() == "gene":
                ident = re.search(r"ID=([^;]+)", parts[8])
                if ident:
                    genes.add(ident.group(1))
            if max_rows and index > max_rows:
                break
    return types, seqids, genes, coords


def genome_seqids(path):
    ids = []
    length = {}
    opener = gzip.open if path.endswith(".gz") else open
    with opener(path, "rt", errors="replace") as handle:
        current = None
        size = 0
        for line in handle:
            if line.startswith(">"):
                if current:
                    length[current] = size
                current = line[1:].strip().split()[0]
                ids.append(current)
                size = 0
            else:
                size += len(line.strip())
        if current:
            length[current] = size
    return ids, length


def main():
    types, seqids, genes, coords = scan_gff(GFF)
    print("== zenodo gff")
    print("  rows:", sum(types.values()), "types:", types.most_common(5))
    print("  genes:", len(genes), "seqids:", len(seqids))
    print("  top seqids:", seqids.most_common(5))

    ids, lengths = genome_seqids(GENOME)
    print("== local genome: %d sequences, %.1f Mb" % (len(ids), sum(lengths.values()) / 1048576.0))
    overlap = set(seqids) & set(ids)
    print("  seqid overlap with zenodo gff:", len(overlap), "/", len(seqids))

    if os.path.exists(OLD_GFF):
        _, old_seqids, old_genes, _ = scan_gff(OLD_GFF)
        print("== figshare gff in manual_annotation: seqids", len(old_seqids), "genes", len(old_genes))
        print("  seqid overlap with zenodo gff:", len(set(old_seqids) & set(seqids)))
        print("  example zenodo:", list(seqids)[:3])
        print("  example figshare:", list(old_seqids)[:3])

    print("== zenodo gff largest seqids by max coordinate (Mb)")
    for key in sorted(coords, key=lambda k: -coords[k])[:8]:
        match = min(lengths.items(), key=lambda kv: abs(kv[1] - coords[key])) if lengths else (None, 0)
        print("  %-28s %8.2f  best-local %-24s %8.2f" % (
            key, coords[key] / 1048576.0, match[0], match[1] / 1048576.0))


if __name__ == "__main__":
    main()
