# -*- coding: utf-8 -*-
"""Parallel ranged downloader with resume, for Zenodo files."""
import os
import sys
import time
from concurrent.futures import ThreadPoolExecutor

import requests

UA = "Mozilla/5.0 lab-task/1.0"
CHUNK = 4 * 1024 * 1024
CONN = 6


def size_of(url):
    r = requests.head(url, headers={"User-Agent": UA}, timeout=60, allow_redirects=True)
    r.raise_for_status()
    return int(r.headers["content-length"]), r.headers.get("accept-ranges")


def fetch_range(url, start, end, dest, idx):
    part = "%s.part%d" % (dest, idx)
    have = os.path.getsize(part) if os.path.exists(part) else 0
    begin = start + have
    if begin > end:
        return part
    for attempt in range(6):
        try:
            r = requests.get(url, headers={"User-Agent": UA, "Range": "bytes=%d-%d" % (begin, end)},
                             stream=True, timeout=(30, 300))
            if r.status_code not in (200, 206):
                raise RuntimeError("HTTP %s" % r.status_code)
            mode = "ab" if os.path.exists(part) else "wb"
            with open(part, mode) as handle:
                for block in r.iter_content(1024 * 512):
                    handle.write(block)
            if os.path.getsize(part) >= (end - start + 1):
                return part
        except Exception as exc:
            print("  chunk %d retry %d: %s" % (idx, attempt + 1, str(exc)[:80]), flush=True)
            time.sleep(2 ** attempt)
    return part


def merge(parts, dest):
    with open(dest, "wb") as out:
        for part in parts:
            with open(part, "rb") as handle:
                while True:
                    block = handle.read(8 * 1024 * 1024)
                    if not block:
                        break
                    out.write(block)
    for part in parts:
        os.remove(part)


def download(url, dest):
    if os.path.exists(dest):
        print("  exists %s (%d)" % (os.path.basename(dest), os.path.getsize(dest)), flush=True)
        return True
    os.makedirs(os.path.dirname(dest), exist_ok=True)
    total, ranges = size_of(url)
    if ranges != "bytes":
        r = requests.get(url, headers={"User-Agent": UA}, stream=True, timeout=(30, 300))
        with open(dest, "wb") as handle:
            for block in r.iter_content(8 * 1024 * 1024):
                handle.write(block)
        return os.path.getsize(dest) == total
    n = max(1, min(CONN, total // CHUNK))
    spans = []
    for i in range(n):
        start = i * CHUNK
        end = total - 1 if i == n - 1 else (i + 1) * CHUNK - 1
        if start <= end:
            spans.append((start, end))
    t0 = time.time()
    with ThreadPoolExecutor(max_workers=len(spans)) as executor:
        parts = list(executor.map(lambda p: fetch_range(url, p[1][0], p[1][1], dest, p[0]), enumerate(spans)))
    merge(parts, dest)
    dt = time.time() - t0
    ok = os.path.getsize(dest) == total
    print("  %s %s %.1f MB in %.0fs (%.2f MB/s)" % (os.path.basename(dest), "OK" if ok else "SIZE-MISMATCH",
          os.path.getsize(dest) / 1048576, dt, os.path.getsize(dest) / 1048576 / max(dt, 1)), flush=True)
    return ok


JOBS = [
    ("https://zenodo.org/api/records/22992204/files/AMO.proteins_and_annotations.gff3.gz/content", r"D:\lab-task\work\dl\amo\AMO.gff3.gz"),
    ("https://zenodo.org/api/records/22992204/files/AMO.cds.fa.gz/content", r"D:\lab-task\work\dl\amo\AMO.cds.fa.gz"),
    ("https://zenodo.org/api/records/22992204/files/AMO.proteins.fa.gz/content", r"D:\lab-task\work\dl\amo\AMO.proteins.fa.gz"),
    ("https://zenodo.org/api/records/20684443/files/Lemna_minuta.gff3/content", r"D:\lab-task\work\dl\lmin\Lmin.gff3"),
    ("https://zenodo.org/api/records/20684443/files/Lemna_minuta_CDS.fasta/content", r"D:\lab-task\work\dl\lmin\Lmin.cds.fa"),
    ("https://zenodo.org/api/records/20684443/files/Lemna_minuta_Protein.fasta/content", r"D:\lab-task\work\dl\lmin\Lmin.pep.fa"),
    ("https://zenodo.org/api/records/7750935/files/Sfla_v1.cdna.gff3/content", r"D:\lab-task\work\dl\sfla\Sfla.gff3"),
    ("https://zenodo.org/api/records/7750935/files/Sfla_v1.proteins.fa/content", r"D:\lab-task\work\dl\sfla\Sfla.pep.fa"),
    ("https://zenodo.org/api/records/18093271/files/05.ANO.zip/content", r"D:\lab-task\work\dl\ohen\05.ANO.zip"),
]


if __name__ == "__main__":
    for url, dest in JOBS:
        print("download", os.path.basename(dest), flush=True)
        try:
            download(url, dest)
        except Exception as exc:
            print("  FAILED", type(exc).__name__, str(exc)[:120], flush=True)
    print("ALL DONE", flush=True)
