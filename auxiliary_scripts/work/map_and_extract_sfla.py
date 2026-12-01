# -*- coding: utf-8 -*-
"""Map the Zenodo Sophora flavescens GFF onto the local NCBI assembly and derive CDS.

seqid mapping (verified by chromosome length):
  Chr1..Chr9        -> CM061062.1 .. CM061070.1
  scaffold_N        -> JAUPTC01 + zero-padded 7-digit N + ".1"   (only if present in genome)
CDS reconstruction uses the GFF phase column to order segments, then translates
and checks start codon / internal stops against the published PEP.
"""
import gzip
import re
from collections import Counter, defaultdict

GFF = r"D:\lab-task\work\dl\sfla\Sfla.gff3"
GENOME = r"D:\lab-task\DATA\data\downloads\5361_Fabales_Fabaceae(Sophora flavescens)\GCA_030762895.1_ZD_Sfla_1.0_genomic.fna.gz"
PEP = r"D:\lab-task\work\dl\sfla\Sfla.pep.fa"
OUT_CDS = r"D:\lab-task\work\dl\sfla\Sfla.derived.cds.fa"

CHR_MAP = {
    "Chr1": "CM061062.1", "Chr2": "CM061063.1", "Chr3": "CM061064.1",
    "Chr4": "CM061065.1", "Chr5": "CM061066.1", "Chr6": "CM061067.1",
    "Chr7": "CM061068.1", "Chr8": "CM061069.1", "Chr9": "CM061070.1",
}

COMP = str.maketrans("ACGTNacgtn", "TGCANtgcan")

CODON = {}
_BASES = "TCAG"
_AA = ("FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG")
for i, aa in enumerate(_AA):
    CODON[_BASES[i // 16] + _BASES[(i // 4) % 4] + _BASES[i % 4]] = aa


def translate(seq):
    return "".join(CODON.get(seq[i:i + 3].upper(), "X") for i in range(0, len(seq) - len(seq) % 3, 3))


def revcomp(seq):
    return seq.translate(COMP)[::-1]


def parse_gff(path):
    tx = {}
    with open(path, "r", encoding="utf-8", errors="replace") as handle:
        for line in handle:
            if line.startswith("#") or not line.strip():
                continue
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 9 or parts[2].upper() != "CDS":
                continue
            parent = re.search(r"Parent=([^;]+)", parts[8])
            if not parent:
                continue
            mrna = parent.group(1).split(",")[0]
            if mrna not in tx:
                tx[mrna] = [parts[0], parts[6], []]
            tx[mrna][2].append((int(parts[3]), int(parts[4]), int(parts[7])))
    return tx


def order_segments(segments, strand):
    unused = list(segments)
    ordered = []
    length = 0
    while unused:
        expected = (3 - (length % 3)) % 3
        candidates = [seg for seg in unused if seg[2] == expected] or unused
        pick = min(candidates, key=lambda s: s[0]) if strand == "+" else max(candidates, key=lambda s: s[1])
        unused.remove(pick)
        ordered.append(pick)
        length += pick[1] - pick[0] + 1
    return ordered


def load_pep(path):
    pep = {}
    with open(path, "r", encoding="utf-8", errors="replace") as handle:
        current = None
        chunks = []
        for line in handle:
            if line.startswith(">"):
                if current:
                    pep[current] = "".join(chunks).strip().rstrip("*")
                current = line[1:].strip().split()[0]
                chunks = []
            else:
                chunks.append(line.strip())
        if current:
            pep[current] = "".join(chunks).strip().rstrip("*")
    return pep


def main():
    tx = parse_gff(GFF)
    print("transcripts with CDS:", len(tx))

    genome_ids = set()
    with gzip.open(GENOME, "rt", encoding="utf-8", errors="replace") as handle:
        for line in handle:
            if line.startswith(">"):
                genome_ids.add(line[1:].strip().split()[0])

    gff_seqids = {v[0] for v in tx.values()}
    mapping = {}
    for seqid in gff_seqids:
        if seqid in CHR_MAP:
            mapping[seqid] = CHR_MAP[seqid]
            continue
        match = re.fullmatch(r"scaffold_(\d+)", seqid)
        if match:
            accession = "JAUPTC01%07d.1" % int(match.group(1))
            if accession in genome_ids:
                mapping[seqid] = accession
    print("mapped seqids: %d / %d" % (len(mapping), len(gff_seqids)))
    unmapped = Counter(v[0] for v in tx.values() if v[0] not in mapping)
    print("unmapped transcripts:", sum(unmapped.values()), unmapped.most_common(3))

    by_seq = defaultdict(list)
    for mrna, (seqid, strand, segs) in tx.items():
        if seqid in mapping:
            by_seq[mapping[seqid]].append((mrna, strand, segs))

    pep = load_pep(PEP)

    stats = Counter()

    def emit(seqid, seq):
        for mrna, strand, segs in by_seq[seqid]:
            ordered = order_segments(segs, strand)
            cds = "".join(seq[s - 1:e] for s, e, _ in ordered)
            if strand == "-":
                cds = revcomp(cds)
            out.write(">%s\n%s\n" % (mrna, cds))
            stats["total"] += 1
            if len(cds) % 3 == 0:
                stats["len_ok"] += 1
            if cds[:3].upper() == "ATG":
                stats["start_ok"] += 1
            protein = translate(cds)
            if protein and "*" not in protein[:-1]:
                stats["clean"] += 1
            if "*" in protein[:-1]:
                stats["internal_stop"] += 1
            reference = pep.get(mrna)
            if reference:
                stats["pep_checked"] += 1
                if protein.rstrip("*") == reference:
                    stats["pep_match"] += 1

    with open(OUT_CDS, "w", encoding="utf-8") as out, \
            gzip.open(GENOME, "rt", encoding="utf-8", errors="replace") as genome:
        current_id = None
        chunks = []
        for line in genome:
            if line.startswith(">"):
                if current_id in by_seq:
                    emit(current_id, "".join(chunks).upper())
                current_id = line[1:].strip().split()[0]
                chunks = []
            else:
                chunks.append(line.strip())
        if current_id in by_seq:
            emit(current_id, "".join(chunks).upper())

    print("CDS written:", OUT_CDS)
    for key in ("total", "len_ok", "start_ok", "clean", "internal_stop", "pep_checked", "pep_match"):
        print("  %-14s %d" % (key, stats[key]))


if __name__ == "__main__":
    main()
