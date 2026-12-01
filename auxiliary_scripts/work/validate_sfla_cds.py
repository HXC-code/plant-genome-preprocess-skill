# -*- coding: utf-8 -*-
"""Validate derived CDS against the published PEP, matching gene IDs to -mRNA-1 records."""
from collections import Counter

PEP = r"D:\lab-task\work\dl\sfla\Sfla.pep.fa"
CDS = r"D:\lab-task\work\dl\sfla\Sfla.derived.cds.fa"

COMP = str.maketrans("ACGTNacgtn", "TGCANtgcan")
_BASES = "TCAG"
_AA = "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"
CODON = {_BASES[i // 16] + _BASES[(i // 4) % 4] + _BASES[i % 4]: _AA[i] for i in range(64)}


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
    pep = {k: v.rstrip("*") for k, v in read_fa(PEP).items()}
    cds = read_fa(CDS)

    stats = Counter()
    by_gene = {}
    for name, seq in cds.items():
        gene = name.split("-mRNA")[0] if "-mRNA" in name else name
        by_gene.setdefault(gene, seq)

    checked = 0
    matched = 0
    mismatched_examples = []
    for gene, seq in by_gene.items():
        reference = pep.get(gene)
        if reference is None:
            stats["gene_without_pep"] += 1
            continue
        checked += 1
        protein = translate(seq).rstrip("*")
        if protein == reference:
            matched += 1
        elif len(mismatched_examples) < 5:
            mismatched_examples.append((gene, len(seq), len(reference), protein[:40], reference[:40]))

    print("cds records:", len(cds), "genes:", len(by_gene), "pep records:", len(pep))
    print("checked:", checked, "matched:", matched, "rate: %.1f%%" % (100.0 * matched / max(checked, 1)))
    print("gene_without_pep:", stats["gene_without_pep"])
    for item in mismatched_examples:
        print("  MISMATCH", item)


if __name__ == "__main__":
    main()
