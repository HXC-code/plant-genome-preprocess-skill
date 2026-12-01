# -*- coding: utf-8 -*-
"""Compare two CDS segment-ordering strategies on Chr1 genes against the published PEP."""
import gzip
import re
from collections import Counter

GFF = r"D:\lab-task\work\dl\sfla\Sfla.gff3"
GENOME = r"D:\lab-task\DATA\data\downloads\5361_Fabales_Fabaceae(Sophora flavescens)\GCA_030762895.1_ZD_Sfla_1.0_genomic.fna.gz"
PEP = r"D:\lab-task\work\dl\sfla\Sfla.pep.fa"
TARGET_SEQID = "Chr1"
SAMPLE = 300

COMP = str.maketrans("ACGTNacgtn", "TGCANtgcan")
_B = "TCAG"
_AA = "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"
CODON = {_B[i // 16] + _B[(i // 4) % 4] + _B[i % 4]: _AA[i] for i in range(64)}


def translate(seq):
    return "".join(CODON.get(seq[i:i + 3].upper(), "X") for i in range(0, len(seq) - len(seq) % 3, 3))


def revcomp(seq):
    return seq.translate(COMP)[::-1]


def parse_gff(seqid):
    tx = {}
    with open(GFF, "r", errors="replace") as handle:
        for line in handle:
            if line.startswith("#") or not line.strip():
                continue
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 9 or parts[2].upper() != "CDS" or parts[0] != seqid:
                continue
            parent = re.search(r"Parent=([^;]+)", parts[8])
            if not parent:
                continue
            mrna = parent.group(1).split(",")[0]
            if mrna not in tx:
                tx[mrna] = [parts[6], []]
            tx[mrna][1].append((int(parts[3]), int(parts[4]), int(parts[7])))
    return tx


def load_pep():
    pep = {}
    with open(PEP, "r", errors="replace") as handle:
        name = None
        chunks = []
        for line in handle:
            if line.startswith(">"):
                if name:
                    pep[name] = "".join(chunks).rstrip("*")
                name = line[1:].strip().split()[0]
                chunks = []
            else:
                chunks.append(line.strip())
        if name:
            pep[name] = "".join(chunks).rstrip("*")
    return pep


def order_phase(segments, strand):
    unused = list(segments)
    ordered = []
    length = 0
    while unused:
        expected = (3 - (length % 3)) % 3
        cands = [s for s in unused if s[2] == expected] or unused
        pick = min(cands, key=lambda s: s[0]) if strand == "+" else max(cands, key=lambda s: s[1])
        unused.remove(pick)
        ordered.append(pick)
        length += pick[1] - pick[0] + 1
    return ordered


def order_coord(segments, strand):
    return sorted(segments, key=lambda s: s[0]) if strand == "+" else sorted(segments, key=lambda s: -s[0])


def build(seq, strand, segments, order_fn):
    cds = "".join(seq[s - 1:e] for s, e, _ in order_fn(segments, strand))
    return revcomp(cds) if strand == "-" else cds


def main():
    tx = parse_gff(TARGET_SEQID)
    pep = load_pep()
    names = list(tx)[:SAMPLE]

    seq = None
    with gzip.open(GENOME, "rt", errors="replace") as handle:
        chunks = []
        for line in handle:
            if line.startswith(">"):
                if seq is not None:
                    break
                if line[1:].strip().split()[0] == "CM061062.1":
                    seq = []
                continue
            if seq is not None:
                seq.append(line.strip())
        if seq is not None:
            seq = "".join(seq).upper()

    if not seq:
        raise SystemExit("Chr1 not found")

    scores = Counter()
    examples = []
    for name in names:
        gene = name.split("-mRNA")[0]
        reference = pep.get(gene)
        if not reference:
            scores["no_pep"] += 1
            continue
        strand, segs = tx[name]
        for label, fn in (("phase", order_phase), ("coord", order_coord)):
            protein = translate(build(seq, strand, segs, fn)).rstrip("*")
            scores[label + "_checked"] += 1
            if protein == reference:
                scores[label + "_match"] += 1
            elif label == "phase" and len(examples) < 2:
                examples.append((name, strand, len(segs), protein[:30], reference[:30]))

    for label in ("phase", "coord"):
        c = scores[label + "_checked"]
        m = scores[label + "_match"]
        print("%-6s checked=%d matched=%d rate=%.1f%%" % (label, c, m, 100.0 * m / max(c, 1)))
    print("no_pep:", scores["no_pep"])
    for ex in examples:
        print("  EX", ex)


if __name__ == "__main__":
    main()
