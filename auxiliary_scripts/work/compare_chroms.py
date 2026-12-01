# -*- coding: utf-8 -*-
"""Compare GFF seqid max-coordinate with genome sequence lengths, to test assembly identity."""
import gzip
import sys
from collections import defaultdict


def gff_max_coords(path):
    coords = defaultdict(int)
    with gzip.open(path, "rt", encoding="utf-8", errors="replace") if path.lower().endswith(".gz") \
            else open(path, "r", encoding="utf-8", errors="replace") as handle:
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


def fasta_lengths(path):
    lengths = {}
    current = None
    size = 0
    opener = gzip.open if path.lower().endswith(".gz") else open
    with opener(path, "rt", encoding="utf-8", errors="replace") as handle:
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
    gff, genome = sys.argv[1], sys.argv[2]
    coords = gff_max_coords(gff)
    lengths = fasta_lengths(genome)

    print("GFF seqids: %d | genome seqs: %d | genome total %.1f Mb" % (
        len(coords), len(lengths), sum(lengths.values()) / 1048576.0))
    print("\nGFF seqid            GFF_max(Mb)   best-match genome seq        len(Mb)   diff(kb)")
    order = sorted(coords.items(), key=lambda kv: -kv[1])
    for seqid, end in order[:15]:
        best = min(lengths.items(), key=lambda kv: abs(kv[1] - end))
        print("%-20s %10.2f   %-24s %9.2f %8.1f" % (
            seqid, end / 1048576.0, best[0], best[1] / 1048576.0, (best[1] - end) / 1024.0))

    print("\ngenome top 12 by length:")
    for key, value in sorted(lengths.items(), key=lambda kv: -kv[1])[:12]:
        print("%-24s %9.2f" % (key, value / 1048576.0))


if __name__ == "__main__":
    main()
