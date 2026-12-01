# -*- coding: utf-8 -*-
"""Test: coordinate order + trim the leading phase bases of the 5'-most CDS segment."""
import gzip
import re
from collections import Counter

GFF = r"D:\lab-task\work\dl\sfla\Sfla.gff3"
GENOME = r"D:\lab-task\DATA\data\downloads\5361_Fabales_Fabaceae(Sophora flavescens)\GCA_030762895.1_ZD_Sfla_1.0_genomic.fna.gz"
PEP = r"D:\lab-task\work\dl\sfla\Sfla.pep.fa"
CDS = r"D:\lab-task\work\dl\sfla\Sfla.derived.cds.fa"
GENOME_ID = "CM061063.1"
SAMPLES = 200

_B = "TCAG"
_AA = "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"
CODON = {_B[i // 16] + _B[(i // 4) % 4] + _B[i % 4]: _AA[i] for i in range(64)}
COMP = str.maketrans("ACGTN", "TGCAN")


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


def main():
    pep = read_fa(PEP)
    cds = read_fa(CDS)

    tx = {}
    with open(GFF, "r", errors="replace") as handle:
        for line in handle:
            if line.startswith("#"):
                continue
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 9 or parts[2].upper() != "CDS" or parts[0] != "Chr2":
                continue
            parent = re.search(r"Parent=([^;]+)", parts[8])
            if not parent:
                continue
            mrna = parent.group(1).split(",")[0]
            tx.setdefault(mrna, [parts[6], []])[1].append(
                (int(parts[3]), int(parts[4]), int(parts[7])))

    bad = []
    for mrna in tx:
        ref = pep.get(mrna.split("-mRNA")[0])
        if ref and translate(cds.get(mrna, "")).rstrip("*") != ref:
            bad.append(mrna)
            if len(bad) >= SAMPLES:
                break
    print("sampled mismatches:", len(bad))

    seq = None
    with gzip.open(GENOME, "rt", errors="replace") as handle:
        chunks = []
        for line in handle:
            if line.startswith(">"):
                if seq is not None:
                    break
                if line[1:].strip().split()[0] == GENOME_ID:
                    seq = []
                continue
            if seq is not None:
                chunks.append(line.strip())
        if seq is not None:
            seq = "".join(chunks).upper()
    if not seq:
        raise SystemExit("target chromosome not found")

    def build_trimmed(strand, segs):
        ordered = sorted(segs, key=lambda s: s[0]) if strand == "+" else sorted(segs, key=lambda s: -s[0])
        pieces = []
        for index, (start, end, phase) in enumerate(ordered):
            if index == 0:
                if strand == "+":
                    pieces.append(seq[start - 1 + phase:end])
                else:
                    pieces.append(seq[start - 1:end - phase])
            else:
                pieces.append(seq[start - 1:end])
        joined = "".join(pieces)
        return joined.translate(COMP)[::-1] if strand == "-" else joined

    scores = Counter()
    detail = []
    for mrna in bad:
        ref = pep[mrna.split("-mRNA")[0]]
        strand, segs = tx[mrna]
        protein = translate(build_trimmed(strand, segs)).rstrip("*")
        scores["checked"] += 1
        if protein == ref:
            scores["match"] += 1
        elif len(detail) < 3:
            detail.append((mrna, strand, len(segs), len(protein), len(ref), protein[:30], ref[:30]))

    print("trimmed-coord checked=%d matched=%d rate=%.1f%%" % (
        scores["checked"], scores["match"], 100.0 * scores["match"] / max(scores["checked"], 1)))
    for d in detail:
        print("  ", d)


if __name__ == "__main__":
    main()
