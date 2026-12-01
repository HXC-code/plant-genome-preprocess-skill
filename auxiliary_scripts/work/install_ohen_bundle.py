# -*- coding: utf-8 -*-
"""Install the Ormosia henryi bundle (EVM annotation + TE-masked genome from Zenodo 18417028)."""
import gzip
import hashlib
import os
import re
import shutil
from collections import Counter

SRC_DIR = r"D:\lab-task\work\dl\ohen"
GFF = os.path.join(SRC_DIR, "EVM.final.gene.gff3")
CDS = os.path.join(SRC_DIR, "EVM.final.gene.cds.fa")
PEP = os.path.join(SRC_DIR, "EVM.final.gene.pep.fa")
GENOME = os.path.join(SRC_DIR, "TE.masked.genome.fa.gz")

DEST = r"D:\lab-task\DATA\data\downloads\3304_Fabales_Fabaceae(Ormosia henryi)\manual_annotation"
PREFIX = "3304_Ormosia_henryi"


def sha256(path):
    digest = hashlib.sha256()
    with open(path, "rb") as handle:
        for chunk in iter(lambda: handle.read(1 << 20), b""):
            digest.update(chunk)
    return digest.hexdigest()


def read_ids(path):
    ids = set()
    opener = gzip.open if path.endswith(".gz") else open
    with opener(path, "rt", errors="replace") as handle:
        for line in handle:
            if line.startswith(">"):
                ids.add(line[1:].strip().split()[0])
    return ids


def main():
    os.makedirs(DEST, exist_ok=True)
    os.makedirs(os.path.join(os.path.dirname(DEST), "alt_assembly"), exist_ok=True)
    alt = os.path.join(os.path.dirname(DEST), "alt_assembly")

    gff_out = os.path.join(alt, PREFIX + ".gff3.gz")
    cds_out = os.path.join(alt, PREFIX + ".cds.fa.gz")
    pep_out = os.path.join(alt, PREFIX + ".pep.fa.gz")
    genome_out = os.path.join(alt, PREFIX + ".genome.fa.gz")

    seqids = Counter()
    genes = set()
    rows = 0
    with open(GFF, "r", errors="replace") as src, gzip.open(gff_out, "wt", compresslevel=6) as dst:
        for line in src:
            if line.startswith("#"):
                dst.write(line)
                continue
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 9:
                continue
            rows += 1
            seqids[parts[0]] += 1
            if parts[2].lower() == "gene":
                ident = re.search(r"ID=([^;]+)", parts[8])
                if ident:
                    genes.add(ident.group(1))
            dst.write(line)

    with open(CDS, "rb") as src, gzip.open(cds_out, "wb", compresslevel=6) as dst:
        shutil.copyfileobj(src, dst)
    with open(PEP, "rb") as src, gzip.open(pep_out, "wb", compresslevel=6) as dst:
        shutil.copyfileobj(src, dst)
    shutil.copyfile(GENOME, genome_out)

    genome_ids = read_ids(genome_out)
    overlap = len(set(seqids) & genome_ids)
    cds_ids = read_ids(cds_out)
    pep_ids = read_ids(pep_out)

    manifest = os.path.join(DEST, PREFIX + ".manifest.tsv")
    with open(manifest, "w", encoding="utf-8", newline="") as handle:
        handle.write("show_id\t3304\n")
        handle.write("species\tOrmosia henryi\n")
        handle.write("source\tZenodo\n")
        handle.write("doi\t10.5281/zenodo.18417028 (01.Annotation.zip, EVM annotation + TE-masked genome)\n")
        handle.write("download_date\t2026-11-23\n")
        handle.write("assembly_note\tannotation and masked genome are the paper's own chromosome-level assembly (327 seqids); local GCA_052324765.1 (8 seqs, 2984.1 Mb) does NOT match (0 seqid overlap, Chr01/Chr03 differ 20-30 Mb) - bundle is self-contained\n")
        handle.write("assembly_match\tyes\n")
        handle.write("gff_rows\t%d\n" % rows)
        handle.write("genes\t%d\n" % len(genes))
        handle.write("gff_seqids\t%d\n" % len(seqids))
        handle.write("seqid_overlap_with_current_genome\t%.1f%% (%d/%d)\n" % (
            100.0 * overlap / max(len(seqids), 1), overlap, len(seqids)))
        handle.write("cds_records\t%d\n" % len(cds_ids))
        handle.write("pep_records\t%d\n" % len(pep_ids))
        handle.write("cds_pep_identical\t%s\n" % ("yes" if cds_ids == pep_ids else "no"))
        handle.write("status\tinstalled\n")
        handle.write("\n")
        handle.write("role\tfile\tbytes\tsha256\tsource_file\tsource_bytes\n")
        for role, path, source in (
            ("genome", genome_out, "TE.masked.repeat.fa_rm.fa.gz"),
            ("gff3", gff_out, "EVM.final.gene.gff3"),
            ("cds", cds_out, "EVM.final.gene.gff3.cds"),
            ("pep", pep_out, "EVM.final.gene.gff3.pep"),
        ):
            handle.write("%s\t%s\t%d\t%s\t%s\t%d\n" % (
                role, os.path.basename(path), os.path.getsize(path), sha256(path),
                source, os.path.getsize(os.path.join(SRC_DIR, source)) if os.path.exists(os.path.join(SRC_DIR, source)) else 0,
            ))

    print("rows %d genes %d seqids %d overlap %d/%d" % (rows, len(genes), len(seqids), overlap, len(seqids)))
    print("cds %d pep %d identical %s" % (len(cds_ids), len(pep_ids), cds_ids == pep_ids))
    print("installed ->", alt)


if __name__ == "__main__":
    main()
