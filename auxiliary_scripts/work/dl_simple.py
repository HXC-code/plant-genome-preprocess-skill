# -*- coding: utf-8 -*-
"""Reliable resumable downloader: one stream per file, several files in parallel."""
import os
import sys
import threading
import time
from concurrent.futures import ThreadPoolExecutor

import requests

UA = "Mozilla/5.0 lab-task/1.0"
LOCK = threading.Lock()


def log(msg):
    with LOCK:
        print(msg, flush=True)


def total_size(url):
    r = requests.head(url, headers={"User-Agent": UA}, timeout=60, allow_redirects=True)
    if r.status_code != 200:
        raise RuntimeError("HEAD %s" % r.status_code)
    return int(r.headers.get("content-length") or 0)


def download(url, dest, tries=10):
    if os.path.exists(dest) and os.path.getsize(dest) > 0:
        log("  exists %s (%d)" % (os.path.basename(dest), os.path.getsize(dest)))
        return True
    os.makedirs(os.path.dirname(dest), exist_ok=True)
    try:
        total = total_size(url)
    except Exception as exc:
        log("  HEAD fail %s: %s" % (os.path.basename(dest), str(exc)[:80]))
        total = 0
    part = dest + ".part"
    attempt = 0
    t_start = time.time()
    while attempt < tries:
        attempt += 1
        have = os.path.getsize(part) if os.path.exists(part) else 0
        if total and have >= total:
            break
        headers = {"User-Agent": UA}
        if have:
            headers["Range"] = "bytes=%d-" % have
        try:
            r = requests.get(url, headers=headers, stream=True, timeout=(30, 180), allow_redirects=True)
            if r.status_code == 416 and total and have >= total:
                break
            if r.status_code not in (200, 206):
                raise RuntimeError("HTTP %s" % r.status_code)
            mode = "ab" if (r.status_code == 206 and have) else "wb"
            if mode == "wb":
                have = 0
            with open(part, mode) as handle:
                last = time.time()
                for block in r.iter_content(1024 * 256):
                    if not block:
                        continue
                    handle.write(block)
                    have += len(block)
                    if time.time() - last > 20:
                        log("    %s %.1f%% %d/%d" % (os.path.basename(dest),
                            100.0 * have / total if total else 0, have, total))
                        last = time.time()
            r.close()
        except Exception as exc:
            log("  retry %d %s: %s" % (attempt, os.path.basename(dest), str(exc)[:90]))
            time.sleep(min(30, 2 ** attempt))
            continue
        if not total or have >= total:
            break
    have = os.path.getsize(part) if os.path.exists(part) else 0
    if total and have == total:
        os.replace(part, dest)
        dt = time.time() - t_start
        log("  OK %s %.1f MB in %.0fs (%.2f MB/s)" % (os.path.basename(dest), have / 1048576, dt, have / 1048576 / max(dt, 1)))
        return True
    log("  INCOMPLETE %s %d/%d" % (os.path.basename(dest), have, total))
    return False


def main():
    jobs = []
    manifest = sys.argv[1] if len(sys.argv) > 1 else None
    if manifest:
        import csv
        with open(manifest, encoding="utf-8") as handle:
            for row in csv.DictReader(handle, delimiter="\t"):
                jobs.append((row["url"], row["dest"]))
    else:
        jobs = [
            ("https://zenodo.org/api/records/22992204/files/AMO.proteins_and_annotations.gff3.gz/content", r"D:\lab-task\work\dl\amo\AMO.gff3.gz"),
            ("https://zenodo.org/api/records/22992204/files/AMO.cds.fa.gz/content", r"D:\lab-task\work\dl\amo\AMO.cds.fa.gz"),
            ("https://zenodo.org/api/records/22992204/files/AMO.proteins.fa.gz/content", r"D:\lab-task\work\dl\amo\AMO.proteins.fa.gz"),
        ]
    with ThreadPoolExecutor(max_workers=4) as executor:
        results = list(executor.map(lambda job: download(job[0], job[1]), jobs))
    log("summary %d/%d ok" % (sum(1 for r in results if r), len(results)))


if __name__ == "__main__":
    main()
