# -*- coding: utf-8 -*-
"""Generic parallel HTTP range download with resume-safe parts."""
import argparse
import os
import subprocess
import sys
import time
from concurrent.futures import ThreadPoolExecutor, as_completed


def part_path(dest, index):
    return dest + '.part%02d' % index


def fetch(url, dest, index, start, end, retries=5, max_time=3600):
    expected = end - start + 1
    path = part_path(dest, index)
    if os.path.exists(path) and os.path.getsize(path) == expected:
        return index, expected, 0.0, 'cached'
    cmd = [
        'curl.exe', '-sS', '-L', '--retry', str(retries), '--retry-delay', '3',
        '--connect-timeout', '30', '--max-time', str(max_time),
        '-r', '%d-%d' % (start, end), '-o', path, url,
    ]
    t0 = time.time()
    proc = subprocess.run(cmd, capture_output=True, text=True)
    elapsed = max(time.time() - t0, 0.001)
    if proc.returncode != 0:
        raise RuntimeError('part %d curl failed: %s' % (index, proc.stderr[-500:]))
    size = os.path.getsize(path)
    if size != expected:
        raise RuntimeError('part %d size %d != %d' % (index, size, expected))
    return index, expected, elapsed, 'ok'


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('url')
    ap.add_argument('total', type=int)
    ap.add_argument('dest')
    ap.add_argument('--parts', type=int, default=16)
    args = ap.parse_args()

    total = args.total
    parts = args.parts
    dest = args.dest
    os.makedirs(os.path.dirname(dest), exist_ok=True)
    chunk = (total + parts - 1) // parts
    print('url=%s' % args.url, flush=True)
    print('parts=%d chunk=%d total=%d dest=%s' % (parts, chunk, total, dest), flush=True)

    done_bytes = 0
    t0 = time.time()
    with ThreadPoolExecutor(max_workers=parts) as pool:
        futures = []
        for i in range(parts):
            start = i * chunk
            end = min(start + chunk - 1, total - 1)
            futures.append(pool.submit(fetch, args.url, dest, i, start, end))
        for future in as_completed(futures):
            index, size, elapsed, state = future.result()
            done_bytes += size
            print('part %02d %-6s %d bytes %.1fs total %.1f%%'
                  % (index, state, size, elapsed, done_bytes / total * 100), flush=True)

    elapsed = time.time() - t0
    print('all parts done in %.1fs (%.2f MB/s)'
          % (elapsed, total / elapsed / 1024 / 1024), flush=True)
    paths = [part_path(dest, i) for i in range(parts)]
    if sum(os.path.getsize(p) for p in paths) != total:
        raise RuntimeError('part total mismatch')
    tmp = dest + '.assembling'
    with open(tmp, 'wb') as out:
        for p in paths:
            with open(p, 'rb') as src:
                while True:
                    block = src.read(8 * 1024 * 1024)
                    if not block:
                        break
                    out.write(block)
    if os.path.getsize(tmp) != total:
        raise RuntimeError('assembled size mismatch')
    os.replace(tmp, dest)
    for p in paths:
        os.remove(p)
    print('written %s %d bytes' % (dest, os.path.getsize(dest)), flush=True)


if __name__ == '__main__':
    main()
