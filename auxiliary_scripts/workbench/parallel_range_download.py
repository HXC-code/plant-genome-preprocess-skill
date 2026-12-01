# -*- coding: utf-8 -*-
"""Parallel HTTP range download for large GigaDB FASTA."""
import os
import subprocess
import sys
import time
from concurrent.futures import ThreadPoolExecutor, as_completed

URL = ('https://s3.ap-northeast-1.wasabisys.com/gigadb-datasets/live/pub/'
       '10.5524/100001_101000/100466/final.genome.fasta')
TOTAL = 834047741
DEST = (r'D:\lab-task\01_DATA_DOWNLOAD\data\downloads'
        r'\193_Fabales_Fabaceae(Ammopiptanthus nanus)\final.genome.fasta')
PARTS = 32
CHUNK = (TOTAL + PARTS - 1) // PARTS


def part_path(index):
    return DEST + '.part%02d' % index


def fetch(index):
    start = index * CHUNK
    end = min(start + CHUNK - 1, TOTAL - 1)
    expected = end - start + 1
    path = part_path(index)
    if os.path.exists(path) and os.path.getsize(path) == expected:
        return index, expected, 0.0, 'cached'
    cmd = [
        'curl.exe', '-sS', '-L', '--retry', '5', '--retry-delay', '2',
        '--connect-timeout', '30', '--max-time', '1800',
        '-r', '%d-%d' % (start, end), '-o', path, URL,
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
    os.makedirs(os.path.dirname(DEST), exist_ok=True)
    old_partial = DEST + '.part'
    if os.path.exists(old_partial):
        os.remove(old_partial)
    print('parts=%d chunk=%d total=%d' % (PARTS, CHUNK, TOTAL), flush=True)

    done_bytes = 0
    t0 = time.time()
    with ThreadPoolExecutor(max_workers=PARTS) as pool:
        futures = [pool.submit(fetch, i) for i in range(PARTS)]
        for future in as_completed(futures):
            index, size, elapsed, state = future.result()
            done_bytes += size
            print('part %02d %-6s %d bytes %.1fs total %.1f%%'
                  % (index, state, size, elapsed, done_bytes / TOTAL * 100), flush=True)
    elapsed = time.time() - t0
    print('all parts done in %.1fs (%.2f MB/s)'
          % (elapsed, TOTAL / elapsed / 1024 / 1024), flush=True)

    part_files = [part_path(i) for i in range(PARTS)]
    for path in part_files:
        if not os.path.exists(path):
            raise RuntimeError('missing ' + path)
    if sum(os.path.getsize(p) for p in part_files) != TOTAL:
        raise RuntimeError('part total mismatch')
    tmp = DEST + '.assembling'
    with open(tmp, 'wb') as out:
        for path in part_files:
            with open(path, 'rb') as src:
                while True:
                    block = src.read(8 * 1024 * 1024)
                    if not block:
                        break
                    out.write(block)
    if os.path.getsize(tmp) != TOTAL:
        raise RuntimeError('assembled size mismatch')
    os.replace(tmp, DEST)
    for path in part_files:
        os.remove(path)
    print('written', DEST, os.path.getsize(DEST), flush=True)


if __name__ == '__main__':
    main()
