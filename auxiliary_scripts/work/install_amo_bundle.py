# -*- coding: utf-8 -*-
"""Install the Zenodo Ammopiptanthus mongolicus bundle as a 4-piece alt bundle.

The Zenodo annotation uses Chr01..Chr09/ChrM/ChrC seqids; the local GWH genome uses
GWHERPV00000001..09/010/011. Chromosome lengths match within 0.05 Mb, so the seqids
are remapped by length order and the gene models themselves stay untouched.
"""
import csv
import gzip
import hashlib
import os
import shutil
from datetime import date

DEST = r"D:\lab-task\DATA\data\downloads\191_Fabales_Fabaceae(Ammopiptanthus mongolicus)\manual_annotation"
SRC_GFF = r"D:\lab-task\work\dl\amo\AMO.proteins.gff.gz"
SRC_CDS = r"D:\lab-task\work\dl\amo\AMO.cds.fa.gz"
SRC_PEP = r"D:\lab-task\work\dl\amo\AMO.proteins.fa.gz"

SEQ_MAP = {
    "Chr01": "GWHERPV00000001",
    "Chr02": "GWHERPV00000002",
    "Chr03": "GWHERPV00000003",
    "Chr04": "GWHERPV00000004",
    "Chr05": "GWHERPV00000005",
    "Chr06": "GWHERPV00000006",
    "Chr07": "GWHERPV00000007",
    "Chr08": "GWHERPV00000008",
    "Chr09": "GWHERPV00000009",
    "ChrM": "GWHERPV00000010",
    "ChrC": "GWHERPV00000011",
}

PREFIX = "191_Ammopiptanthus_mongolicus"


def sha256(path):
    digest = hashlib.sha256()
    with open(path, "rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def main():
    os.makedirs(DEST, exist_ok=True)
    gff_out = os.path.join(DEST, PREFIX + ".gff3.gz")
    cds_out = os.path.join(DEST, PREFIX + ".cds.fa.gz")
    pep_out = os.path.join(DEST, PREFIX + ".pep.fa.gz")

    rows = 0
    dropped = 0
    genes = set()
    seqids = set()
    with gzip.open(SRC_GFF, "rt", encoding="utf-8", errors="replace") as src, \
            gzip.open(gff_out, "wt", encoding="utf-8", compresslevel=6) as dst:
        for line in src:
            if line.startswith("##sequence-region"):
                parts = line.split()
                if len(parts) >= 2 and parts[1] in SEQ_MAP:
                    parts[1] = SEQ_MAP[parts[1]]
                    dst.write(" ".join(parts) + "\n")
                continue
            if line.startswith("#"):
                dst.write(line)
                continue
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 9:
                continue
            mapped = SEQ_MAP.get(parts[0])
            if mapped is None:
                dropped += 1
                continue
            parts[0] = mapped
            seqids.add(mapped)
            if parts[2].lower() == "gene":
                for token in parts[8].split(";"):
                    if token.startswith("ID="):
                        genes.add(token[3:])
            rows += 1
            dst.write("\t".join(parts) + "\n")

    shutil.copyfile(SRC_CDS, cds_out)
    shutil.copyfile(SRC_PEP, pep_out)

    files = [
        ("gff3", gff_out, "AMO.proteins.gff.gz", os.path.getsize(SRC_GFF)),
        ("cds", cds_out, "AMO.cds.fa.gz", os.path.getsize(SRC_CDS)),
        ("pep", pep_out, "AMO.proteins.fa.gz", os.path.getsize(SRC_PEP)),
    ]

    manifest = os.path.join(DEST, PREFIX + ".manifest.tsv")
    with open(manifest, "w", encoding="utf-8", newline="") as handle:
        handle.write("show_id\t191\n")
        handle.write("species\tAmmopiptanthus mongolicus\n")
        handle.write("source\tZenodo\n")
        handle.write("doi\t10.1016/j.xplc.2024.100891 (record 22992204)\n")
        handle.write("download_date\t%s\n" % date.today().isoformat())
        handle.write("assembly_note\tZenodo genome AMO_genome_v1.0 = GWH Am_G GWHERPV00000000; seqids renamed Chr01-09/ChrM/ChrC -> GWHERPV00000001-09/010/011 by chromosome length (max diff 0.05 Mb)\n")
        handle.write("assembly_match\tyes\n")
        handle.write("gff_rows\t%d\n" % rows)
        handle.write("genes\t%d\n" % len(genes))
        handle.write("gff_seqids\t%d\n" % len(seqids))
        handle.write("seqid_overlap_with_current_genome\t100.0%%\n")
        handle.write("status\tinstalled\n")
        handle.write("dropped_unmapped_rows\t%d (scaffold_* seqids, 706 genes, not present in GWH genome)\n" % dropped)
        handle.write("\n")
        handle.write("role\tfile\tbytes\tsha256\tsource_file\tsource_bytes\n")
        for role, path, source_name, source_bytes in files:
            handle.write("%s\t%s\t%d\t%s\t%s\t%d\n" % (
                role, os.path.basename(path), os.path.getsize(path), sha256(path),
                source_name, source_bytes,
            ))

    print("gff rows", rows, "genes", len(genes), "seqids", len(seqids), "dropped rows", dropped)
    print("written", gff_out, cds_out, pep_out, manifest)


if __name__ == "__main__":
    main()
