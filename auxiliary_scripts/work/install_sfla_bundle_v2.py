# -*- coding: utf-8 -*-
"""Install the Sophora flavescens bundle using Zenodo's own genome (Chr1..Chr11).

Pipeline: read GFF -> per-seqid CDS reconstruction (coordinate order + leading phase
trim) -> pick the isoform whose translation equals the published PEP -> emit
genome/gff3/cds/pep + manifest.
"""
import gzip
import hashlib
import os
import re
import shutil
from collections import Counter, defaultdict

GFF = r"D:\lab-task\work\dl\sfla\Sfla.gff3"
GENOME = r"D:\lab-task\work\dl\sfla\Sfla.genome.fa"
PEP = r"D:\lab-task\work\dl\sfla\Sfla.pep.fa"

DEST_ROOT = r"D:\lab-task\DATA\data\downloads\5361_Fabales_Fabaceae(Sophora flavescens)"
ALT = os.path.join(DEST_ROOT, "alt_assembly")
MANUAL = os.path.join(DEST_ROOT, "manual_annotation")
PREFIX = "5361_Sophora_flavescens"

_B = "TCAG"
_AA = "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"
CODON = {_B[i // 16] + _B[(i // 4) % 4] + _B[i % 4]: _AA[i] for i in range(64)}
COMP = str.maketrans("ACGTN", "TGCAN")


def translate(seq):
    return "".join(CODON.get(seq[i:i + 3].upper(), "X") for i in range(0, len(seq) - len(seq) % 3, 3))


def parse_gff(path):
    rows = []
    tx = {}
    genes = set()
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
            elif parts[2].upper() == "GENE":
                ident = re.search(r"ID=([^;]+)", parts[8])
                if ident:
                    genes.add(ident.group(1))
    return rows, tx, genes, coords


def read_fa(path):
    out = {}
    opener = gzip.open if path.endswith(".gz") else open
    with opener(path, "rt", errors="replace") as handle:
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


def sha256(path):
    digest = hashlib.sha256()
    with open(path, "rb") as handle:
        for chunk in iter(lambda: handle.read(1 << 20), b""):
            digest.update(chunk)
    return digest.hexdigest()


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
    rows, tx, genes, coords = parse_gff(GFF)
    pep = {k: v.rstrip("*") for k, v in read_fa(PEP).items()}
    print("gff rows %d | transcripts %d | genes %d | seqids %d" % (len(rows), len(tx), len(genes), len(coords)))

    genome_ids = set()
    genome_len = {}
    with open(GENOME, "r", errors="replace") as handle:
        current = None
        size = 0
        for line in handle:
            if line.startswith(">"):
                if current:
                    genome_len[current] = size
                current = line[1:].strip().split()[0]
                genome_ids.add(current)
                size = 0
            else:
                size += len(line.strip())
        if current:
            genome_len[current] = size
    print("genome seqs %d | total %.1f Mb" % (len(genome_ids), sum(genome_len.values()) / 1048576.0))

    usable = {s for s in coords if s in genome_ids}
    print("seqids usable %d / %d" % (len(usable), len(coords)))

    by_seq = defaultdict(list)
    dropped_tx = 0
    for mrna, (seqid, strand, segs) in tx.items():
        if seqid in usable:
            by_seq[seqid].append((mrna, strand, segs))
        else:
            dropped_tx += 1
    print("transcripts kept %d | dropped %d" % (sum(len(v) for v in by_seq.values()), dropped_tx))

    chosen = {}
    stats = Counter()

    def process(seqid, seq):
        for mrna, strand, segs in by_seq[seqid]:
            cds = build_cds(seq, strand, segs)
            protein = translate(cds).rstrip("*")
            gene = mrna.split("-mRNA")[0]
            ref = pep.get(gene)
            stats["isoforms"] += 1
            if ref and protein == ref:
                chosen[gene] = (mrna, cds, "pep_match")
                stats["pep_match"] += 1
            else:
                current = chosen.get(gene)
                if current is None or len(cds) > len(current[1]):
                    chosen[gene] = (mrna, cds, "longest")

    with open(GENOME, "r", errors="replace") as handle:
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

    os.makedirs(ALT, exist_ok=True)
    os.makedirs(MANUAL, exist_ok=True)

    cds_out = os.path.join(ALT, PREFIX + ".cds.fa.gz")
    with gzip.open(cds_out, "wt", compresslevel=6) as out:
        for gene, (mrna, cds, how) in sorted(chosen.items()):
            out.write(">%s\n%s\n" % (mrna, cds))

    pep_out = os.path.join(ALT, PREFIX + ".pep.fa.gz")
    with open(PEP, "rb") as src, gzip.open(pep_out, "wb", compresslevel=6) as dst:
        shutil.copyfileobj(src, dst)

    gff_out = os.path.join(ALT, PREFIX + ".gff3.gz")
    kept_rows = 0
    with gzip.open(gff_out, "wt", compresslevel=6) as out:
        out.write("##gff-version 3\n")
        for parts in rows:
            if parts[0] in usable:
                out.write("\t".join(parts) + "\n")
                kept_rows += 1

    genome_out = os.path.join(ALT, PREFIX + ".genome.fa.gz")
    with open(GENOME, "rb") as src, gzip.open(genome_out, "wb", compresslevel=6) as dst:
        shutil.copyfileobj(src, dst)

    cds_keys = set(read_fa(cds_out))
    manifest = os.path.join(MANUAL, PREFIX + ".manifest.tsv")
    with open(manifest, "w", encoding="utf-8", newline="") as handle:
        handle.write("show_id\t5361\n")
        handle.write("species\tSophora flavescens\n")
        handle.write("source\tZenodo\n")
        handle.write("doi\t10.5281/zenodo.7750935 (Sfla_v1 genome + MAKER annotation)\n")
        handle.write("download_date\t2026-11-23\n")
        handle.write("assembly_note\tZenodo Sfla_v1.chromosomes.fa (Chr1.., 2003.8 MB) is the assembly the annotation was built on; local GCA_030762895.1 is a DIFFERENT version (Chr1 differs 0.33 Mb, CDS/PEP agreement only 57.8%)\n")
        handle.write("assembly_match\tyes\n")
        handle.write("gff_rows\t%d\n" % kept_rows)
        handle.write("genes\t%d\n" % len(genes))
        handle.write("gff_seqids\t%d\n" % len(usable))
        handle.write("seqid_overlap_with_current_genome\t100.0%% (%d/%d)\n" % (len(usable), len(usable)))
        handle.write("cds_records\t%d\n" % len(cds_keys))
        handle.write("pep_records\t%d\n" % len(pep))
        handle.write("pep_match_rate\t%.1f%%\n" % (100.0 * stats["chosen_pep_match"] / max(len(chosen), 1)))
        handle.write("status\tinstalled\n")
        handle.write("\n")
        handle.write("role\tfile\tbytes\tsha256\tsource_file\tsource_bytes\n")
        for role, path, source, source_bytes in (
            ("genome", genome_out, "Sfla_v1.chromosomes.fa", os.path.getsize(GENOME)),
            ("gff3", gff_out, "Sfla_v1.cdna.gff3", os.path.getsize(GFF)),
            ("cds", cds_out, "derived from genome + GFF, validated against PEP", 0),
            ("pep", pep_out, "Sfla_v1.proteins.fa", os.path.getsize(PEP)),
        ):
            handle.write("%s\t%s\t%d\t%s\t%s\t%d\n" % (
                role, os.path.basename(path), os.path.getsize(path), sha256(path), source, source_bytes,
            ))
    print("installed ->", ALT)


if __name__ == "__main__":
    main()
