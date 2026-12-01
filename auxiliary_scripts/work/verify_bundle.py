# -*- coding: utf-8 -*-
"""Verify a public annotation bundle against the local genome (same-assembly check)."""
import gzip
import json
import re
import sys
from collections import Counter

STRUCTURAL = {
    "gene", "mrna", "transcript", "exon", "cds",
    "five_prime_utr", "three_prime_utr", "utr",
}


def open_maybe_gz(path):
    if path.lower().endswith(".gz"):
        return gzip.open(path, "rt", encoding="utf-8", errors="replace")
    return open(path, "r", encoding="utf-8", errors="replace")


def read_genome_seqids(path):
    seqids = set()
    with open_maybe_gz(path) as handle:
        for line in handle:
            if line.startswith(">"):
                seqids.add(line[1:].strip().split()[0])
    return seqids


def read_gff(path):
    types = Counter()
    seqids = Counter()
    genes = set()
    mrnas = set()
    sources = Counter()
    with open_maybe_gz(path) as handle:
        for line in handle:
            if not line or line.startswith("#"):
                continue
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 9:
                continue
            ftype = parts[2]
            low = ftype.lower()
            types[ftype] += 1
            if low not in STRUCTURAL:
                continue
            seqids[parts[0]] += 1
            sources[parts[1]] += 1
            attrs = parts[8]
            ident = re.search(r"ID=([^;]+)", attrs)
            if low == "gene" and ident:
                genes.add(ident.group(1))
            if low in ("mrna", "transcript") and ident:
                mrnas.add(ident.group(1))
    return types, seqids, genes, mrnas, sources


def read_fasta_ids(path):
    ids = set()
    with open_maybe_gz(path) as handle:
        for line in handle:
            if line.startswith(">"):
                ids.add(line[1:].strip().split()[0])
    return ids


def main():
    genome, gff, cds, pep = sys.argv[1:5]
    out = sys.argv[5] if len(sys.argv) > 5 else None

    genome_ids = read_genome_seqids(genome)
    types, gff_seqids, genes, mrnas, sources = read_gff(gff)
    cds_ids = read_fasta_ids(cds)
    pep_ids = read_fasta_ids(pep)

    overlap = set(gff_seqids) & genome_ids

    result = {
        "genome": genome,
        "genome_sequences": len(genome_ids),
        "genome_examples": sorted(genome_ids)[:5],
        "gff": gff,
        "gff_types": dict(types.most_common(8)),
        "gff_structural_seqids": len(gff_seqids),
        "gff_seqid_in_genome": len(overlap),
        "seqid_overlap_pct": round(100.0 * len(overlap) / max(1, len(gff_seqids)), 2),
        "gff_seqid_examples": sorted(gff_seqids)[:5],
        "genes": len(genes),
        "transcripts": len(mrnas),
        "gff_sources": dict(sources.most_common(3)),
        "cds": cds,
        "cds_records": len(cds_ids),
        "pep": pep,
        "pep_records": len(pep_ids),
        "cds_pep_identical": cds_ids == pep_ids,
        "cds_pep_jaccard": round(len(cds_ids & pep_ids) / max(1, len(cds_ids | pep_ids)), 4),
        "cds_minus_transcripts": len(cds_ids - mrnas),
        "transcripts_minus_cds": len(mrnas - cds_ids),
    }
    print(json.dumps(result, ensure_ascii=False, indent=1))
    if out:
        with open(out, "w", encoding="utf-8") as handle:
            json.dump(result, handle, ensure_ascii=False, indent=1)


if __name__ == "__main__":
    main()
