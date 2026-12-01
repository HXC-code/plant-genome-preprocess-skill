# -*- coding: utf-8 -*-
"""Match the 65 annotation-gap species against NCBI plant assembly summaries."""
import csv
import re
from pathlib import Path

WORK = Path(r"D:\lab-task\work")
COLS = [
    "assembly_accession", "bioproject", "biosample", "wgs_master", "refseq_category",
    "taxid", "species_taxid", "organism_name", "infraspecific_name", "isolate",
    "version_status", "assembly_level", "release_type", "genome_rep", "seq_rel_date",
    "asm_name", "asm_submitter", "gbrs_paired_asm", "paired_asm_comp", "ftp_path",
    "excluded_from_refseq", "relation_to_type_material", "asm_not_live_date",
    "assembly_type", "group", "genome_size", "genome_size_ungapped", "replicon_type",
    "release_type2", "submitter", "annotated",
]


def norm(text: str) -> str:
    text = text.lower().replace("-", "").replace(".", "").replace("_", "")
    text = re.sub(r"[^a-z0-9 ]", " ", text)
    return re.sub(r"\s+", " ", text).strip()


def species_key(name: str) -> str:
    name = name.strip()
    name = re.sub(r"\s+(L|sp\.?|subsp\..*)$", "", name, flags=re.I)
    words = norm(name).split()
    return " ".join(words[:2]) if len(words) >= 2 else norm(name)


def read_summary(path: Path):
    rows = []
    if not path.exists():
        return rows
    with path.open(encoding="utf-8", errors="replace") as handle:
        header = None
        for line in handle:
            if line.startswith("#"):
                if line.startswith("#assembly_accession"):
                    raw = line.lstrip("#").rstrip("\n").split("\t")
                    header = raw
                continue
            if not line.strip():
                continue
            parts = line.rstrip("\n").split("\t")
            if header and len(parts) >= len(header):
                rows.append(dict(zip(header, parts)))
            elif len(parts) >= 20:
                rows.append(dict(zip(COLS, parts)))
    return rows


def main():
    gaps = list(csv.DictReader((WORK / "annotation_gap_65.csv").open(encoding="utf-8-sig")))
    keys = {species_key(row["Species"]): row for row in gaps}
    print("gap species:", len(keys))

    refseq = read_summary(WORK / "refseq_plant_summary.txt")
    genbank = read_summary(WORK / "genbank_plant_summary.txt")
    print("refseq plant rows:", len(refseq), "genbank plant rows:", len(genbank))

    hits = []
    for source, rows in (("refseq", refseq), ("genbank", genbank)):
        for row in rows:
            organism = row.get("organism_name", "")
            if not organism:
                continue
            ok = norm(organism)
            match_key = None
            for key in keys:
                genus, epithet = key.split()[0], " ".join(key.split()[1:])
                tokens = ok.split()
                if tokens and tokens[0] == genus and epithet and epithet in tokens:
                    match_key = key
                    break
            if not match_key:
                continue
            gap = keys[match_key]
            hits.append(
                {
                    "show_id": gap["show_id"],
                    "species_code": gap.get("species_code", ""),
                    "species": gap["Species"],
                    "current_status": gap["status"],
                    "source": source,
                    "accession": row.get("assembly_accession"),
                    "asm_name": row.get("asm_name"),
                    "organism_name": organism,
                    "infraspecific": row.get("infraspecific_name", ""),
                    "refseq_category": row.get("refseq_category"),
                    "assembly_level": row.get("assembly_level"),
                    "genome_size": row.get("genome_size"),
                    "gbrs_paired_asm": row.get("gbrs_paired_asm"),
                    "paired_asm_comp": row.get("paired_asm_comp"),
                    "ftp_path": row.get("ftp_path"),
                    "seq_rel_date": row.get("seq_rel_date"),
                    "submitter": row.get("asm_submitter") or row.get("submitter", ""),
                    "current_genome": gap["current_genome"],
                }
            )

    hits.sort(key=lambda r: (int(r["show_id"]), r["source"], -(int(r["genome_size"]) if (r["genome_size"] or "").isdigit() else 0)))

    out = WORK / "ncbi_gap_assemblies.tsv"
    fields = list(hits[0].keys()) if hits else ["show_id"]
    with out.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t")
        writer.writeheader()
        writer.writerows(hits)
    print("matched rows:", len(hits), "->", out)

    covered = {h["species_code"] for h in hits}
    missing = [row["Species"] for row in gaps if row["species_code"] not in covered]
    print("species with >=1 NCBI assembly:", len(covered))
    print("species without any NCBI hit:", len(missing))
    for name in missing:
        print("  ", name)


if __name__ == "__main__":
    main()
