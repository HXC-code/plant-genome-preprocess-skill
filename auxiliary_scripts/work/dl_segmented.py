# -*- coding: utf-8 -*-
"""Segmented parallel downloader: split a big file into N byte ranges, resume each, then concatenate.

Zenodo in this network gives ~0.05 MB/s per connection but ~0.29 MB/s with 4 parallel
connections, so segmenting is the only way to make a 2 GB file practical.
"""
import os
import shutil
import sys
import threading
import time

import requests

UA = "Mozilla/5.0 lab-task/1.0"
BLOCK = 128 * 1024


def log(msg):
    print(msg, flush=True)


def total_size(url):
    r = requests.head(url, headers={"User-Agent": UA}, timeout=60, allow_redirects=True)
    if r.status_code != 200:
        raise RuntimeError("HEAD %s" % r.status_code)
    return int(r.headers.get("content-length") or 0)


class Segment:
    def __init__(self, url, path, start, end, index):
        self.url = url
        self.path = path
        self.start = start
        self.end = end
        self.index = index
        self.done = False

    @property
    def size(self):
        return self.end - self.start + 1

    def run(self):
        attempt = 0
        stall = 0
        while True:
            have = os.path.getsize(self.path) if os.path.exists(self.path) else 0
            if have >= self.size:
                self.done = True
                return
            attempt += 1
            if attempt > 3000:
                log("seg %d gave up" % self.index)
                return
            begin = self.start + have
            headers = {"User-Agent": UA, "Range": "bytes=%d-%d" % (begin, self.end)}
            before = have
            try:
                with requests.get(self.url, headers=headers, stream=True,
                                  timeout=(30, 120), allow_redirects=True) as r:
                    if r.status_code == 416:
                        self.done = True
                        return
                    if r.status_code != 206:
                        raise RuntimeError("HTTP %s (need 206)" % r.status_code)
                    with open(self.path, "ab") as handle:
                        for block in r.iter_content(BLOCK):
                            if not block:
                                continue
                            handle.write(block)
                            have += len(block)
                            if have >= self.size:
                                break
            except Exception as exc:
                if have <= before:
                    stall += 1
                    time.sleep(min(30, 2 + stall * 3))
                else:
                    stall = 0
                    time.sleep(1)
                continue
            if have >= self.size:
                self.done = True
                return


def main():
    url = sys.argv[1]
    dest = sys.argv[2]
    n = int(sys.argv[3]) if len(sys.argv) > 3 else 8

    total = total_size(url)
    log("total %.1f MB, %d segments" % (total / 1048576, n))

    if os.path.exists(dest) and os.path.getsize(dest) == total:
        log("already complete")
        return

    part = dest + ".part"
    seg_paths = ["%s.seg%d" % (dest, i) for i in range(n)]
    if os.path.exists(part) and not os.path.exists(seg_paths[0]):
        os.replace(part, seg_paths[0])
        log("reused legacy .part for segment 0 (%d bytes)" % os.path.getsize(seg_paths[0]))

    chunk = total // n
    segments = []
    for i in range(n):
        start = i * chunk
        end = (total - 1) if i == n - 1 else (start + chunk - 1)
        segments.append(Segment(url, seg_paths[i], start, end, i))

    threads = [threading.Thread(target=s.run, daemon=True) for s in segments]
    for t in threads:
        t.start()

    t0 = time.time()
    while any(t.is_alive() for t in threads):
        time.sleep(30)
        got = sum(os.path.getsize(p) if os.path.exists(p) else 0 for p in seg_paths)
        speed = got / 1048576.0 / max(time.time() - t0, 1)
        log("  %.1f%% %.1f/%.1f MB (%.3f MB/s)" % (100.0 * got / total, got / 1048576, total / 1048576, speed))

    got = sum(os.path.getsize(p) if os.path.exists(p) else 0 for p in seg_paths)
    if got < total:
        log("INCOMPLETE %d/%d — segment files kept for resume" % (got, total))
        return

    log("concatenating ...")
    with open(dest, "wb") as out:
        for path in seg_paths:
            with open(path, "rb") as handle:
                shutil.copyfileobj(handle, out)
    for path in seg_paths:
        os.remove(path)
    log("OK %s %.1f MB in %.0f min" % (os.path.basename(dest), os.path.getsize(dest) / 1048576, (time.time() - t0) / 60))


if __name__ == "__main__":
    main()
