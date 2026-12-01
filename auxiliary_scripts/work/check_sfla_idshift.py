# -*- coding: utf-8 -*-
"""Are mismatching derived proteins present in the PEP set under a different gene ID?"""
from collections import Counter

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


def main():
    pep = read_fa(PEP)
    cds = read_fa(CDS)
    pep_index = {}
    for gene, protein in pep.items():
        pep_index.setdefault(protein.rstrip("*"), gene)

    scores = Counter()
    relocated = []
    for mrna, seq in cds.items():
        gene = mrna.split("-mRNA")[0]
        protein = translate(seq).rstrip("*")
        if protein == pep.get(gene, "").rstrip("*"):
            scores["match"] += 1
            continue
        scores["mismatch"] += 1
        other = pep_index.get(protein)
        if other:
            scores["found_under_other_id"] += 1
            if len(relocated) < 6:
                relocated.append((gene, other))
        scores["length_same"] += 1 if len(protein) == len(pep.get(gene, "").rstrip("*")) else 0

    print(dict(scores))
    for item in relocated:
        print("  derived", item[0], "equals pep", item[1])


if __name__ == "__main__":
    main()
