# -*- coding: utf-8 -*-
"""Per-seqid match rate of derived CDS vs published PEP."""
import re
from collections import Counter, defaultdict

GFF = r"D:\lab-task\work\dl\sfla\Sfla.gff3"
PEP = r"D:\lab-task\work\dl\sfla\Sfla.pep.fa"
CDS = r"D:\lab-task\work\dl\sfla\Sfla.derived.cds.fa"

_B = "TCAG"
_AA = "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"
CODON = {_B[i // 16] + _B[(i // 4) % 4] + _B[i % 4]: _AA[i] for i in range(64)}


def translate(seq):
    return "".join(CODON.get(seq[i:i + 3].upper(), "X") for i in range(0, len(seq) - len(seq) % 3, 3))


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


def mrna_seqids():
    mapping = {}
    with open(GFF, "r", errors="replace") as handle:
        for line in handle:
            if line.startswith("#"):
                continue
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 9 or parts[2].upper() != "MRNA":
                continue
            ident = re.search(r"ID=([^;]+)", parts[8])
            if ident:
                mapping[ident.group(1)] = parts[0]
    return mapping


def main():
    mrna2seq = mrna_seqids()
    pep = read_fa(PEP)
    cds = read_fa(CDS)

    groups = defaultdict(lambda: [0, 0])
    for name, seq in cds.items():
        seqid = mrna2seq.get(name, "?")
        if seqid.startswith("Chr"):
            group = "chr"
        else:
            num = re.search(r"\d+", seqid)
            value = int(num.group()) if num else -1
            group = "scaffold<100" if value < 100 else ("scaffold<1000" if value < 1000 else "scaffold>=1000")
        gene = name.split("-mRNA")[0]
        reference = pep.get(gene)
        if not reference:
            continue
        groups[group][0] += 1
        if translate(seq).rstrip("*") == reference:
            groups[group][1] += 1

    print("mrna->seqid:", len(mrna2seq), "| cds:", len(cds), "| pep:", len(pep))
    for group, (checked, matched) in sorted(groups.items()):
        print("  %-16s checked=%-6d matched=%-6d rate=%.1f%%" % (
            group, checked, matched, 100.0 * matched / max(checked, 1)))


if __name__ == "__main__":
    main()
