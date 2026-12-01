# -*- coding: utf-8 -*-
"""Check NCBI FTP directories for GFF/CDS/PEP availability per candidate assembly."""
import csv
import re
import time
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path

import requests

WORK = Path(r"D:\lab-task\work")
UA = {"User-Agent": "Mozilla/5.0 lab-task/1.0"}


def list_dir(session, ftp_path):
    url = ftp_path.rstrip("/") + "/"
    for attempt in range(4):
        try:
            r = session.get(url, timeout=(20, 90))
            if r.status_code != 200:
                return None, "HTTP %s" % r.status_code
            files = {}
            for match in re.finditer(r'href="([^"?/][^"]*)"', r.text):
                name = match.group(1)
                files[name] = files.get(name, 0)
            return files, None
        except Exception as exc:
            if attempt == 3:
                return None, "%s: %s" % (type(exc).__name__, str(exc)[:80])
            time.sleep(1 + attempt)
    return None, "unknown"


def check(row, session):
    files, error = list_dir(session, row["ftp_path"])
    record = dict(row)
    record["dir_ok"] = files is not None
    record["dir_error"] = error or ""
    record["has_gff"] = False
    record["has_cds"] = False
    record["has_pep"] = False
    record["has_genome"] = False
    if files:
        for name in files:
            if name.endswith("_genomic.gff.gz"):
                record["has_gff"] = True
            if name.endswith("_cds_from_genomic.fna.gz"):
                record["has_cds"] = True
            if name.endswith("_protein.faa.gz"):
                record["has_pep"] = True
            if name.endswith("_genomic.fna.gz"):
                record["has_genome"] = True
        record["file_list"] = ";".join(sorted(files))
    return record


def main():
    src = WORK / "ncbi_gap_assemblies.tsv"
    rows = list(csv.DictReader(src.open(encoding="utf-8"), delimiter="\t"))
    print("assemblies to check:", len(rows))
    out_rows = []
    with ThreadPoolExecutor(max_workers=6) as executor:
        futures = {executor.submit(check, row, requests.Session()) : row for row in rows}
        for index, future in enumerate(as_completed(futures), 1):
            record = future.result()
            record.setdefault("file_list", "")
            out_rows.append(record)
            if index % 10 == 0 or index == len(rows):
                print("progress=%d/%d" % (index, len(rows)), flush=True)
    out_rows.sort(key=lambda r: (int(r["show_id"]), -(int(r["genome_size"]) if (r["genome_size"] or "").isdigit() else 0)))
    fields = list(rows[0].keys()) + ["dir_ok", "dir_error", "has_gff", "has_cds", "has_pep", "has_genome", "file_list"]
    dest = WORK / "ncbi_gap_ftp_check.tsv"
    with dest.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t", extrasaction="ignore")
        writer.writeheader()
        writer.writerows(out_rows)
    complete = [r for r in out_rows if r["has_gff"] and r["has_cds"] and r["has_pep"]]
    print("assemblies with full annotation bundle:", len(complete))
    species = sorted({r["species"] for r in complete}, key=str)
    print("species:", len(species))
    for name in species:
        print("  ", name)


if __name__ == "__main__":
    main()
