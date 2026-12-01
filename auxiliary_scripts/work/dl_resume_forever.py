# -*- coding: utf-8 -*-
"""Resumable downloader that never gives up on mid-stream disconnects.

Zenodo drops the TCP connection every 5-25 MB in this network, so the only
reliable strategy is: Range request from the last byte, reconnect, repeat.
"""
import csv
import os
import sys
import time

import requests

UA = "Mozilla/5.0 lab-task/1.0"
BLOCK = 128 * 1024
MAX_ATTEMPTS = 2000


def log(msg):
    print(msg, flush=True)


def head_total(url):
    try:
        r = requests.head(url, headers={"User-Agent": UA}, timeout=60, allow_redirects=True)
        if r.status_code == 200:
            return int(r.headers.get("content-length") or 0)
    except Exception as exc:
        log("  HEAD fail: %s" % str(exc)[:80])
    return 0


def fetch(url, dest):
    part = dest + ".part"
    os.makedirs(os.path.dirname(dest), exist_ok=True)
    if os.path.exists(dest) and os.path.getsize(dest) > 0:
        log("skip (complete file exists) %s %d" % (os.path.basename(dest), os.path.getsize(dest)))
        return True

    total = head_total(url)
    start = time.time()
    attempt = 0
    stall = 0

    while attempt < MAX_ATTEMPTS:
        have = os.path.getsize(part) if os.path.exists(part) else 0
        if total and have >= total:
            break
        attempt += 1
        headers = {"User-Agent": UA}
        if have:
            headers["Range"] = "bytes=%d-" % have
        before = have
        try:
            with requests.get(url, headers=headers, stream=True, timeout=(30, 120),
                              allow_redirects=True) as r:
                if r.status_code == 416:
                    break
                if r.status_code not in (200, 206):
                    raise RuntimeError("HTTP %s" % r.status_code)
                mode = "ab" if (r.status_code == 206 and have) else "wb"
                if mode == "wb":
                    have = 0
                last = time.time()
                with open(part, mode) as handle:
                    for block in r.iter_content(BLOCK):
                        if not block:
                            continue
                        handle.write(block)
                        have += len(block)
                        if time.time() - last > 30:
                            pct = 100.0 * have / total if total else 0
                            speed = (have - before) / 1048576.0 / max(time.time() - last, 1)
                            log("  %s %.1f%% %d/%d (%.2f MB/s)" % (
                                os.path.basename(dest), pct, have, total, speed))
                            last = time.time()
        except Exception as exc:
            log("  reconnect %d %s: %s" % (attempt, os.path.basename(dest), str(exc)[:80]))
            if have <= before:
                stall += 1
                time.sleep(min(60, 3 + stall * 5))
            else:
                stall = 0
                time.sleep(2)
            continue

        if not total or have >= total:
            break
        # clean end of stream but file still short: server closed politely
        if have <= before:
            stall += 1
            log("  short stream %d at %d/%d, retry in %ds" % (attempt, have, total, min(60, 3 + stall * 5)))
            time.sleep(min(60, 3 + stall * 5))

    have = os.path.getsize(part) if os.path.exists(part) else 0
    if total and have == total:
        os.replace(part, dest)
        dt = time.time() - start
        log("OK %s %.1f MB in %.0fs (%.2f MB/s avg)" % (
            os.path.basename(dest), have / 1048576, dt, have / 1048576 / max(dt, 1)))
        return True
    log("INCOMPLETE %s %d/%d" % (os.path.basename(dest), have, total))
    return False


def main():
    manifest = sys.argv[1]
    jobs = []
    with open(manifest, encoding="utf-8") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            if row.get("url", "").strip():
                jobs.append((row["url"].strip(), row["dest"].strip()))
    ok = 0
    for url, dest in jobs:
        log("=== %s" % os.path.basename(dest))
        ok += 1 if fetch(url, dest) else 0
    log("summary %d/%d ok" % (ok, len(jobs)))


if __name__ == "__main__":
    main()
