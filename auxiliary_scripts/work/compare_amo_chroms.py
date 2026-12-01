# -*- coding: utf-8 -*-
"""Compare chromosome lengths between the Zenodo GFF and the local GWH genome."""
import gzip
import re
import sys
from collections import defaultdict

GRID = r"D:\lab-task\DATA\data\downloads\191_Fabales_Fabaceae(Ammopiptanthus mongolicus)\GWHERPV00000000.genome.fasta.gz"
GFF = r"D:\lab-task\work\dl\amo\AMO.proteins.gff.gz"


def gff_max_coords(path):
    coords = defaultdict(int)
    with gzip.open(path, "rt", encoding="utf-8", errors="replace") as handle:
        for line in handle:
            if line.startswith("#"):
                continue
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 9:
                continue
            end = int(parts[4])
            if end > coords[parts[0]]:
                coords[parts[0]] = end
    return coords


def fasta_lengths(path, limit=20):
    """Return {seqid: length_bp} for the first `limit` records + top by length."""
    lengths = {}
    current = None
    size = 0
    with gzip.open(path, "rt", encoding="utf-8", errors="replace") as handle:
        for line in handle:
            if line.startswith(">"):
                if current is not None:
                    lengths[current] = size
                current = line[1:].strip().split()[0]
                size = 0
            else:
                size += len(line.strip())
    if current is not None:
        lengths[current] = size
    return lengths


def main():
    coords = gff_max_coords(GFF)
    chrom = {key: value for key, value in coords.items() if key.startswith("Chr")}
    print("=== GFF chromosome max coordinates (Mb) ===")
    for key in sorted(chrom):
        print("%-8s %10.2f" % (key, chrom[key] / 1048576.0))

    lengths = fasta_lengths(GRID)
    print("\n=== local genome records: total %d, total %.1f Mb ===" % (len(lengths), sum(lengths.values()) / 1048576.0))
    top = sorted(lengths.items(), key=lambda kv: -kv[1])[:15]
    print("top 15 by length:")
    for key, value in top:
        print("%-22s %10.2f" % (key, value / 1048576.0))

    print("\n=== first 12 records by file order ===")
    for index, (key, value) in enumerate(list(lengths.items())[:12]):
        print("%-22s %10.2f" % (key, value / 1048576.0))


if __name__ == "__main__":
    main()
