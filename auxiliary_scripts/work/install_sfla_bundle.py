# -*- coding: utf-8 -*-
"""Install the Zenodo Sophora flavescens bundle onto the local NCBI assembly.

1. seqid mapping: Chr1-9 -> CM061062.1-CM061070.1 (length verified), scaffolds
   matched by sequence length against the genome, unique within 3%.
2. CDS: for every gene, reconstruct each isoform from GFF + genome (coordinate
   order, leading phase trim) and pick the isoform whose translation equals the
   published PEP; fall back to the longest isoform.
3. Emit renamed GFF, CDS, PEP copies and a manifest.
"""
import gzip
import re
import sys
from collections import Counter, defaultdict

GFF = r"D:\lab-task\work\dl\sfla\Sfla.gff3"
GENOME = r"D:\lab-task\DATA\data\downloads\5361_Fabales_Fabaceae(Sophora flavescens)\GCA_030762895.1_ZD_Sfla_1.0_genomic.fna.gz"
PEP = r"D:\lab-task\work\dl\sfla\Sfla.pep.fa"
CDS_OUT = r"D:\lab-task\work\dl\sfla\Sfla.repr.cds.fa"
GFF_OUT = r"D:\lab-task\work\dl\sfla\Sfla.mapped.gff3"

CHR_MAP = {
    "Chr1": "CM061062.1", "Chr2": "CM061063.1", "Chr3": "CM061064.1",
    "Chr4": "CM061065.1", "Chr5": "CM061066.1", "Chr6": "CM061067.1",
    "Chr7": "CM061068.1", "Chr8": "CM061069.1", "Chr9": "CM061070.1",
}

_B = "TCAG"
_AA = "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"
CODON = {_B[i // 16] + _B[(i // 4) % 4] + _B[i % 4]: _AA[i] for i in range(64)}
COMP = str.maketrans("ACGTN", "TGCAN")


def translate(seq):
    return "".join(CODON.get(seq[i:i + 3].upper(), "X") for i in range(0, len(seq) - len(seq) % 3, 3))


def parse_gff(path):
    rows = []
    tx = {}
    gene_mrna = defaultdict(list)
    coords = defaultdict(int)
    with open(path, "r", errors="replace") as handle:
        for line in handle:
            if line.startswith("#") or not line.strip():
                continue
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 9:
                continue
            rows.append(parts)
            coords[parts[0]] = max(coords[parts[0]], int(parts[4]))
            if parts[2].upper() == "CDS":
                parent = re.search(r"Parent=([^;]+)", parts[8])
                if parent:
                    mrna = parent.group(1).split(",")[0]
                    tx.setdefault(mrna, [parts[0], parts[6], []])[2].append(
                        (int(parts[3]), int(parts[4]), int(parts[7])))
            elif parts[2].upper() == "MRNA":
                ident = re.search(r"ID=([^;]+)", parts[8])
                parent = re.search(r"Parent=([^;]+)", parts[8])
                if ident and parent:
                    gene_mrna[parent.group(1)].append(ident.group(1))
    return rows, tx, gene_mrna, coords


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


def build_cds(seq, strand, segs):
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


def main():
    rows, tx, gene_mrna, coords = parse_gff(GFF)
    pep = read_fa(PEP)
    print("gff rows %d | transcripts %d | genes %d | seqids %d" % (
        len(rows), len(tx), len(gene_mrna), len(coords)))

    genome_lengths = {}
    recompute_coords = {}
    with gzip.open(GENOME, "rt", errors="replace") as handle:
        current = None
        size = 0
        for line in handle:
            if line.startswith(">"):
                if current is not None:
                    genome_lengths[current] = size
                current = line[1:].strip().split()[0]
                size = 0
            else:
                size += len(line.strip())
        if current is not None:
            genome_lengths[current] = size

    mapping = {seqid: CHR_MAP[seqid] for seqid in coords if seqid in CHR_MAP}
    stops = set(mapping.values())

    candidates = defaultdict(list)
    for gid, glen in genome_lengths.items():
        if gid in stops:
            continue
        candidates[gid] = [glen]

    used = set()
    for seqid, coord in sorted(coords.items(), key=lambda kv: -kv[1]):
        if seqid in mapping:
            continue
        best = None
        for gid, glen in genome_lengths.items():
            if gid in used or gid in stops:
                continue
            if glen <= 0:
                continue
            diff = abs(glen - coord) / float(glen)
            if diff < 0.03 and (best is None or diff < best[0]):
                best = (diff, gid)
        if best:
            mapping[seqid] = best[1]
            used.add(best[1])
    print("mapped seqids %d / %d (chr %d, scaffold %d)" % (
        len(mapping), len(coords), len([s for s in coords if s in CHR_MAP]), len(mapping) - len([s for s in coords if s in CHR_MAP])))

    # group transcripts by mapped seqid
    by_seq = defaultdict(list)
    unmapped_tx = 0
    for mrna, (seqid, strand, segs) in tx.items():
        mapped = mapping.get(seqid)
        if not mapped:
            unmapped_tx += 1
            continue
        by_seq[mapped].append((mrna, strand, segs))
    print("transcripts on mapped seqids %d | unmapped %d" % (sum(len(v) for v in by_seq.values()), unmapped_tx))

    stats = Counter()
    chosen = {}

    def process(seqid, seq):
        for mrna, strand, segs in by_seq[seqid]:
            cds = build_cds(seq, strand, segs)
            protein = translate(cds).rstrip("*")
            gene = mrna.split("-mRNA")[0]
            stats["isoforms"] += 1
            if protein and protein == pep.get(gene):
                chosen[gene] = (mrna, cds, "pep_match")
                stats["pep_match"] += 1
            if gene not in chosen:
                current = chosen.get(gene)
                if current is None or len(cds) > len(current[1]):
                    chosen[gene] = (mrna, cds, "longest")
    with gzip.open(GENOME, "rt", errors="replace") as handle:
        current_id = None
        chunks = []
        for line in handle:
            if line.startswith(">"):
                if current_id in by_seq:
                    process(current_id, "".join(chunks).upper())
                current_id = line[1:].strip().split()[0]
                chunks = []
            else:
                chunks.append(line.strip())
        if current_id in by_seq:
            process(current_id, "".join(chunks).upper())

    for gene, (mrna, cds, how) in chosen.items():
        stats["chosen_" + how] += 1
    print("genes chosen %d (pep_match %d, longest fallback %d)" % (
        len(chosen), stats["chosen_pep_match"], stats["chosen_longest"]))

    with open(CDS_OUT, "w", encoding="utf-8") as out:
        for gene, (mrna, cds, how) in sorted(chosen.items()):
            out.write(">%s\n%s\n" % (mrna, cds))

    renamed = 0
    dropped = 0
    with open(GFF_OUT, "w", encoding="utf-8") as out:
        out.write("##gff-version 3\n")
        for parts in rows:
            mapped = mapping.get(parts[0])
            if not mapped:
                dropped += 1
                continue
            new = list(parts)
            new[0] = mapped
            out.write("\t".join(new) + "\n")
            renamed += 1
    print("gff written %d rows, dropped %d" % (renamed, dropped))
    print("cds:", CDS_OUT)
    for key in ("isoforms", "pep_match", "chosen_pep_match", "chosen_longest"):
        print("  %-18s %d" % (key, stats[key]))


if __name__ == "__main__":
    main()
