# -*- coding: utf-8 -*-
"""Sweep GWH for the 65 annotation-gap species and parse per-file download links."""
import csv
import json
import re
import time
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path

import requests

WORK = Path(r"D:\lab-task\work")
API = "https://ngdc.cncb.ac.cn/gwh/gwhSearch/api"
UA = {"User-Agent": "Mozilla/5.0 lab-task/1.0"}
ROLES = ("DNA", "GFF", "Feature", "RNA", "CDS", "Protein")


def parse_links(html):
    links = {}
    for href, label in re.findall(r"<a href='([^']+)'>([^<]+)</a>", html or ""):
        links[label.strip()] = href
    return links


def search(row):
    species = row["Species"]
    record = {"show_id": row["show_id"], "species_code": row.get("species_code", ""), "species": species,
              "current_status": row["status"], "hits": []}
    session = requests.Session()
    session.headers.update(UA)
    payload = None
    for attempt in range(1, 4):
        try:
            response = session.get(API, params={"query_box": species, "page": 1, "size": 50}, timeout=60)
            response.raise_for_status()
            payload = response.json()
            break
        except Exception as exc:
            if attempt == 3:
                record["error"] = "%s: %s" % (type(exc).__name__, str(exc)[:100])
            else:
                time.sleep(attempt * 2)
    if payload:
        for item in payload.get("data", []):
            attrs = item.get("attrs", {})
            links = parse_links(attrs.get("download"))
            size = attrs.get("genome_size")
            record["hits"].append({
                "gwh_id": item.get("id"),
                "type": item.get("type"),
                "title": item.get("title"),
                "genome_size": size if isinstance(size, int) else (int(size) if str(size).isdigit() else None),
                "has_annotation": attrs.get("has_annotation"),
                "source": attrs.get("source"),
                "assembly_level": attrs.get("assembly_level"),
                "country": attrs.get("country"),
                "papers": attrs.get("papers"),
                "roles": ",".join(sorted(links)) or "",
                "dna": links.get("DNA", ""),
                "gff": links.get("GFF", ""),
                "cds": links.get("CDS", ""),
                "protein": links.get("Protein", ""),
                "rna": links.get("RNA", ""),
            })
    return record


def main():
    rows = [r for r in csv.DictReader((WORK / "annotation_gap_65.csv").open(encoding="utf-8-sig"))]
    print("species:", len(rows))
    results = []
    with ThreadPoolExecutor(max_workers=4) as executor:
        futures = [executor.submit(search, row) for row in rows]
        for index, future in enumerate(as_completed(futures), 1):
            results.append(future.result())
            if index % 10 == 0 or index == len(rows):
                print("progress=%d/%d" % (index, len(rows)), flush=True)
    results.sort(key=lambda r: int(r["show_id"]))
    (WORK / "gwh_gap_sweep.json").write_text(json.dumps(results, ensure_ascii=False, indent=1), encoding="utf-8")

    flat = []
    for record in results:
        for hit in record["hits"]:
            flat.append({**{k: record[k] for k in ("show_id", "species_code", "species", "current_status")}, **hit})
    fields = ["show_id", "species_code", "species", "current_status", "gwh_id", "type", "title", "genome_size",
              "has_annotation", "source", "assembly_level", "country", "papers", "roles", "dna", "gff", "cds",
              "protein", "rna"]
    with (WORK / "gwh_gap_sweep.tsv").open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t", extrasaction="ignore")
        writer.writeheader()
        writer.writerows(flat)

    nuc = [h for h in flat if (h["genome_size"] or 0) >= 80_000_000]
    print("nuclear-scale hits (>=80Mb):", len(nuc))
    annotated_nuc = [h for h in nuc if h["gff"] and h["cds"] and h["protein"]]
    print("nuclear hits with GFF+CDS+Protein links:", len(annotated_nuc))
    species = sorted({h["species"] for h in annotated_nuc})
    for name in species:
        best = [h for h in annotated_nuc if h["species"] == name]
        print("  ", name, [(h["gwh_id"], h["genome_size"]) for h in best[:3]])


if __name__ == "__main__":
    main()
