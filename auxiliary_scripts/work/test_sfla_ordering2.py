# -*- coding: utf-8 -*-
"""Take mismatching Chr2 genes and compare phase-chain vs coordinate ordering against PEP."""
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

    # collect GFF CDS rows for Chr2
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

    # pick mismatching genes
    bad = []
    for mrna in tx:
        ref = pep.get(mrna.split("-mRNA")[0])
        if not ref:
            continue
        if translate(cds.get(mrna, "")).rstrip("*") != ref:
            bad.append(mrna)
            if len(bad) >= SAMPLES:
                break
    print("Chr2 transcripts:", len(tx), "sampled mismatches:", len(bad))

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

    def order_phase(segs, strand):
        unused = list(segs)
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

    def order_coord(segs, strand):
        return sorted(segs, key=lambda s: s[0]) if strand == "+" else sorted(segs, key=lambda s: -s[0])

    def build(strand, segs, fn):
        c = "".join(seq[s - 1:e] for s, e, _ in fn(segs, strand))
        if strand == "-":
            c = c.translate(str.maketrans("ACGTN", "TGCAN"))[::-1]
        return c

    scores = Counter()
    detail = []
    for mrna in bad:
        ref = pep[mrna.split("-mRNA")[0]]
        strand, segs = tx[mrna]
        for label, fn in (("phase", order_phase), ("coord", order_coord)):
            p = translate(build(strand, segs, fn)).rstrip("*")
            scores[label + "_checked"] += 1
            if p == ref:
                scores[label + "_match"] += 1
            elif label == "coord" and len(detail) < 3:
                detail.append((mrna, strand, len(segs), len(p), len(ref), p[:35], ref[:35]))

    for label in ("phase", "coord"):
        c = scores[label + "_checked"]
        m = scores[label + "_match"]
        print("%-6s checked=%d matched=%d rate=%.1f%%" % (label, c, m, 100.0 * m / max(c, 1)))
    for d in detail:
        print("  ", d)


if __name__ == "__main__":
    main()
