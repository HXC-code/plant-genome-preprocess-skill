# -*- coding: utf-8 -*-
"""Structural self-consistency: GFF CDS spans vs CDS sequence lengths vs PEP translation."""
import re
from collections import Counter

GFF = r"D:\lab-task\work\dl\ohen\EVM.final.gene.gff3"
CDS = r"D:\lab-task\work\dl\ohen\EVM.final.gene.cds.fa"
PEP = r"D:\lab-task\work\dl\ohen\EVM.final.gene.pep.fa"


def read_fa(path):
    out = {}
    with open(path, "r", errors="replace") as handle:
        name = None
        chunks = []
        for line in handle:
            if line.startswith(">"):
                if name:
                    out[name] = "".join(chunks)
                name = line[1:].strip().split()[0]
                chunks = []
            else:
                chunks.append(line.strip())
        if name:
            out[name] = "".join(chunks)
    return out


def main():
    spans = Counter()
    with open(GFF, "r", errors="replace") as handle:
        for line in handle:
            if line.startswith("#"):
                continue
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 9 or parts[2].upper() != "CDS":
                continue
            parent = re.search(r"Parent=([^;]+)", parts[8])
            if parent:
                spans[parent.group(1).split(",")[0]] += int(parts[4]) - int(parts[3]) + 1

    cds = read_fa(CDS)
    pep = read_fa(PEP)

    stats = Counter()
    deltas = Counter()
    for mrna, seq in cds.items():
        gff_len = spans.get(mrna, 0)
        delta = len(seq) - gff_len
        deltas[delta] += 1
        stats["checked"] += 1
        if delta == 0:
            stats["exact"] += 1
        elif delta == 3:
            stats["plus_stop"] += 1

    print("cds records", len(cds), "| gff spans", len(spans))
    print("length delta distribution:", deltas.most_common(5))
    print("exact match: %d, +3 (stop codon kept): %d" % (stats["exact"], stats["plus_stop"]))

    bad = Counter()
    for name, protein in pep.items():
        if not protein:
            continue
        core = protein[:-1] if protein.endswith("*") else protein
        if "*" in core:
            bad["internal_stop"] += 1
        if protein.startswith("M"):
            bad["start_M"] += 1
        bad["total"] += 1
    print("PEP: total %d, startswith M %d (%.1f%%), internal stop %d" % (
        bad["total"], bad["start_M"], 100.0 * bad["start_M"] / max(bad["total"], 1), bad["internal_stop"]))
    print("sample protein:", list(pep.items())[0][1][:60])


if __name__ == "__main__":
    main()
