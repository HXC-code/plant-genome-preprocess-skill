# -*- coding: utf-8 -*-
"""Sequential, rate-limit-friendly Zenodo/Dryad sweep (resumable)."""
import csv
import json
import re
import time
from pathlib import Path

import requests

WORK = Path(r"D:\lab-task\work")
STATE = WORK / "repo_gap_sweep.json"
UA = {"User-Agent": "lab-task/1.0"}
ANNOT_PAT = re.compile(r"(gff|gff3|cds|protein|pep|gene|annotation|anno)", re.I)


def get(session, url, params, tries=5):
    delay = 3
    for attempt in range(tries):
        try:
            r = session.get(url, params=params, timeout=60)
            if r.status_code == 429:
                time.sleep(delay)
                delay = min(60, delay * 2)
                continue
            return r
        except Exception:
            time.sleep(delay)
            delay = min(60, delay * 2)
    return None


def zenodo(session, species):
    out = []
    r = get(session, "https://zenodo.org/api/records", {"q": "%s genome annotation" % species, "size": 20})
    if r is None or r.status_code != 200:
        return out, "zenodo %s" % (r.status_code if r is not None else "fail")
    data = r.json()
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
        out.append({"source": "zenodo", "doi": hit.get("doi", ""), "record": str(hit.get("id")),
                    "title": title[:140],
                    "files": ";".join("%s(%d)" % (n, f.get("size", 0)) for n, f in zip(names, files))[:1200],
                    "file_count": len(files)})
    return out, None


def dryad(session, species):
    out = []
    r = get(session, "https://datadryad.org/api/v2/search", {"q": "%s genome" % species, "per_page": 10})
    if r is None or r.status_code != 200:
        return out, "dryad %s" % (r.status_code if r is not None else "fail")
    data = r.json()
    words = species.lower().split()[:2]
    for item in data.get("_embedded", {}).get("stash:datasets", []):
        title = item.get("title", "")
        abstract = re.sub(r"<[^>]+>", " ", item.get("abstract", "") or "")
        text = (title + " " + abstract).lower()
        if not all(w in text for w in words):
            continue
        out.append({"source": "dryad", "doi": item.get("doi", ""), "record": str(item.get("identifier", "")),
                    "title": title[:140], "files": abstract[:400], "file_count": 0})
    return out, None


def main():
    rows = [r for r in csv.DictReader((WORK / "annotation_gap_65.csv").open(encoding="utf-8-sig"))]
    state = json.loads(STATE.read_text(encoding="utf-8")) if STATE.exists() else []
    done = {str(r["show_id"]) for r in state if not r.get("errors")}
    session = requests.Session()
    session.headers.update(UA)
    for row in rows:
        if row["show_id"] in done:
            continue
        record = {"show_id": row["show_id"], "species_code": row.get("species_code", ""),
                  "species": row["Species"], "status": row["status"], "hits": [], "errors": []}
        for fn in (zenodo, dryad):
            hits, error = fn(session, row["Species"])
            record["hits"].extend(hits)
            if error:
                record["errors"].append(error)
            time.sleep(2)
        state = [r for r in state if r["show_id"] != record["show_id"]]
        state.append(record)
        state.sort(key=lambda r: int(r["show_id"]))
        STATE.write_text(json.dumps(state, ensure_ascii=False, indent=1), encoding="utf-8")
        print(row["show_id"], row["Species"], len(record["hits"]), record["errors"], flush=True)

    flat = []
    for record in state:
        for hit in record["hits"]:
            flat.append({**{k: record[k] for k in ("show_id", "species_code", "species", "status")}, **hit})
    if flat:
        fields = ["show_id", "species_code", "species", "status", "source", "doi", "record", "title", "file_count", "files"]
        with (WORK / "repo_gap_sweep.tsv").open("w", encoding="utf-8", newline="") as handle:
            writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t", extrasaction="ignore")
            writer.writeheader()
            writer.writerows(flat)
    print("done. species with hits:", len({h["species_code"] for h in flat}))


if __name__ == "__main__":
    main()
