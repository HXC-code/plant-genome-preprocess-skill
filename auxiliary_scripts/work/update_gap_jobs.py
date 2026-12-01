# -*- coding: utf-8 -*-
"""Update current_gap_jobs.tsv rows after a bundle is installed."""
import csv
import sys

PATH = r"D:\lab-task\01_DATA_DOWNLOAD\resources\current_gap_jobs.tsv"

UPDATES = {
    "191": {
        "current_gff_or_gtf": "manual_annotation/191_Ammopiptanthus_mongolicus.gff3.gz",
        "current_cds": "manual_annotation/191_Ammopiptanthus_mongolicus.cds.fa.gz",
        "current_pep": "manual_annotation/191_Ammopiptanthus_mongolicus.pep.fa.gz",
        "missing_roles": "",
        "current_bundle": "manual",
        "status": "complete",
        "reason": "Zenodo 22992204 (Plant Commun 2024) EVM annotation; Zenodo genome = GWH Am_G GWHERPV00000000, seqids renamed by chromosome length (11 seqids, 100% overlap); 46,905 genes; CDS/PEP 60,946 IDs identical",
        "last_checked": "2026-11-23T12:35:00",
    },
    "3304": {
        "current_genome": "alt_assembly/3304_Ormosia_henryi.genome.fa.gz",
        "current_gff_or_gtf": "alt_assembly/3304_Ormosia_henryi.gff3.gz",
        "current_cds": "alt_assembly/3304_Ormosia_henryi.cds.fa.gz",
        "current_pep": "alt_assembly/3304_Ormosia_henryi.pep.fa.gz",
        "missing_roles": "",
        "current_bundle": "alt_assembly",
        "status": "complete",
        "reason": "Zenodo 18417028 EVM annotation + TE-masked genome (member-level extraction, 205 MB); 39,017 genes, 327/327 seqids overlap, CDS=PEP=39,017 identical; local GCA_052324765.1 rejected (0 seqid overlap, Chr01/Chr03 differ 20-30 Mb); old figshare manual_annotation kept but unused",
        "last_checked": "2026-11-23T17:05:00",
    },
}


def main():
    only = sys.argv[1:] or list(UPDATES)
    with open(PATH, "r", encoding="utf-8", newline="") as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
        fieldnames = list(rows[0].keys())

    changed = 0
    for row in rows:
        patch = UPDATES.get(row["show_id"])
        if not patch or row["show_id"] not in only:
            continue
        row.update(patch)
        changed += 1

    with open(PATH, "w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)

    print("updated rows:", changed)


if __name__ == "__main__":
    main()
