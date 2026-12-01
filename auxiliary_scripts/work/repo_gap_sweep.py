# -*- coding: utf-8 -*-
"""Sweep Zenodo and Dryad for genome annotation packages of the 65 gap species."""
import csv
import json
import re
import time
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path

import requests

WORK = Path(r"D:\lab-task\work")
UA = {"User-Agent": "lab-task/1.0"}
ANNOT_PAT = re.compile(r"(gff|gff3|cds|protein|pep|gene|annotation|anno)", re.I)


def zenodo(session, species):
    out = []
    try:
        r = session.get("https://zenodo.org/api/records",
                        params={"q": "%s genome annotation" % species, "size": 20}, timeout=45)
        if r.status_code != 200:
            return out, "HTTP %s" % r.status_code
        data = r.json()
    except Exception as exc:
        return out, "%s: %s" % (type(exc).__name__, str(exc)[:80])
    words = species.lower().split()[:2]
    for hit in data.get("hits", {}).get("hits", []):
        meta = hit.get("metadata", {})
        title = meta.get("title", "")
        desc = re.sub(r"<[^>]+>", " ", meta.get("description", "") or "")
        text = (title + " " + desc).lower()
        if not all(w in text for w in words):
            continue
        files = hit.get("files", []) or []
        names = [f.get("key", "") for f in files]
        if not any(ANNOT_PAT.search(n) for n in names):
            continue
        out.append({
            "source": "zenodo",
            "doi": hit.get("doi", ""),
            "record": str(hit.get("id")),
            "title": title[:140],
            "files": ";".join("%s(%d)" % (n, f.get("size", 0)) for n, f in zip(names, files))[:900],
            "file_count": len(files),
        })
    return out, None


def dryad(session, species):
    out = []
    try:
        r = session.get("https://datadryad.org/api/v2/search",
                        params={"q": "%s genome" % species, "per_page": 10}, timeout=45)
        if r.status_code != 200:
            return out, "HTTP %s" % r.status_code
        data = r.json()
    except Exception as exc:
        return out, "%s: %s" % (type(exc).__name__, str(exc)[:80])
    words = species.lower().split()[:2]
    for item in data.get("_embedded", {}).get("stash:datasets", []):
        title = item.get("title", "")
        abstract = re.sub(r"<[^>]+>", " ", item.get("abstract", "") or "")
        text = (title + " " + abstract).lower()
        if not all(w in text for w in words):
            continue
        out.append({
            "source": "dryad",
            "doi": item.get("doi", ""),
            "record": str(item.get("identifier", "")),
            "title": title[:140],
            "files": abstract[:500],
            "file_count": 0,
        })
    return out, None


def one(row, session):
    species = row["Species"]
    record = {"show_id": row["show_id"], "species_code": row.get("species_code", ""),
              "species": species, "status": row["status"], "hits": [], "errors": []}
    for fn in (zenodo, dryad):
        hits, error = fn(session, species)
        record["hits"].extend(hits)
        if error:
            record["errors"].append("%s:%s" % (fn.__name__, error))
    return record


def main():
    rows = [r for r in csv.DictReader((WORK / "annotation_gap_65.csv").open(encoding="utf-8-sig"))]
    results = []
    with ThreadPoolExecutor(max_workers=4) as executor:
        futures = [executor.submit(one, row, requests.Session()) for row in rows]
        for index, future in enumerate(as_completed(futures), 1):
            results.append(future.result())
            if index % 10 == 0 or index == len(rows):
                print("progress=%d/%d" % (index, len(rows)), flush=True)
    results.sort(key=lambda r: int(r["show_id"]))
    (WORK / "repo_gap_sweep.json").write_text(json.dumps(results, ensure_ascii=False, indent=1), encoding="utf-8")

    flat = []
    for record in results:
        for hit in record["hits"]:
            flat.append({**{k: record[k] for k in ("show_id", "species_code", "species", "status")}, **hit})
    if flat:
        fields = ["show_id", "species_code", "species", "status", "source", "doi", "record", "title", "file_count", "files"]
        with (WORK / "repo_gap_sweep.tsv").open("w", encoding="utf-8", newline="") as handle:
            writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t", extrasaction="ignore")
            writer.writeheader()
            writer.writerows(flat)
    print("species with repo hits:", len({h["species_code"] for h in flat}))
    for record in results:
        if record["hits"]:
            print(" ", record["show_id"], record["species"], [(h["source"], h["record"]) for h in record["hits"]])
        if record["errors"]:
            print("  ERR", record["species"], record["errors"])


if __name__ == "__main__":
    main()
