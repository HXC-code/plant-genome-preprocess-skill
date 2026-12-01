# -*- coding: utf-8 -*-
"""Measure whether Zenodo gives more aggregate bandwidth to parallel Range requests."""
import threading
import time

import requests

UA = "Mozilla/5.0 lab-task/1.0"
URL = "https://zenodo.org/api/records/7750935/files/Sfla_v1.chromosomes.fa/content"
SEG_MB = 4
N = 4
DURATION = 25


def probe(index, out):
    start = index * 40 * 1024 * 1024
    end = start + SEG_MB * 1024 * 1024 - 1
    got = 0
    t0 = time.time()
    try:
        with requests.get(URL, headers={"User-Agent": UA, "Range": "bytes=%d-%d" % (start, end)},
                          stream=True, timeout=(20, 60)) as r:
            for block in r.iter_content(64 * 1024):
                got += len(block)
                if time.time() - t0 > DURATION:
                    break
    except Exception as exc:
        out[index] = ("ERR", str(exc)[:50], got, time.time() - t0)
        return
    out[index] = ("OK", "", got, time.time() - t0)


def main():
    out = {}
    threads = [threading.Thread(target=probe, args=(i, out)) for i in range(N)]
    t0 = time.time()
    for t in threads:
        t.start()
    for t in threads:
        t.join()
    total = 0
    for i in range(N):
        status, err, got, dt = out.get(i, ("MISS", "", 0, 0))
        total += got
        print("conn %d: %s %s %.1f MB in %.1fs (%.3f MB/s)" % (i, status, err, got / 1048576, dt, got / 1048576 / max(dt, 0.1)))
    print("aggregate %.3f MB/s over %.1fs" % (total / 1048576 / (time.time() - t0), time.time() - t0))


if __name__ == "__main__":
    main()
