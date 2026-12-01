# -*- coding: utf-8 -*-
import os, requests, time
from concurrent.futures import ThreadPoolExecutor, as_completed

SESSION = requests.Session()
SESSION.headers.update({'User-Agent':'Mozilla/5.0'})

def fetch_range(url, path, start, end, expect):
    have = os.path.getsize(path) if os.path.exists(path) else 0
    if have >= expect:
        return path, have
    headers = {'Range': f'bytes={start+have}-{end}'}
    for attempt in range(4):
        try:
            with requests.get(url, headers=headers, stream=True, timeout=(30, 120)) as r:
                if r.status_code not in (200, 206):
                    raise RuntimeError(f'status {r.status_code}')
                mode = 'ab' if have and r.status_code == 206 else 'wb'
                with open(path, mode) as f:
                    for b in r.iter_content(1024*1024):
                        if b:
                            f.write(b); have += len(b)
                            if have >= expect: break
            if have >= expect:
                return path, have
            headers = {'Range': f'bytes={start+have}-{end}'}
        except Exception as e:
            print('retry', os.path.basename(path), attempt, repr(e), flush=True)
            time.sleep(3)
            have = os.path.getsize(path) if os.path.exists(path) else 0
    return path, have

def run_job(d, url, base, nparts, chunk, total, only_part=None):
    print('JOB', base, 'total', total, flush=True)
    tasks = []
    for i in range(nparts):
        p = os.path.join(d, base + f'.part{i:02d}')
        start = i * chunk
        end = min(start + chunk - 1, total - 1)
        expect = end - start + 1
        if only_part is not None and i != only_part:
            continue
        tasks.append((i, p, start, end, expect))
    with ThreadPoolExecutor(max_workers=8) as ex:
        futs = {ex.submit(fetch_range, url, p, s, e, want): (i, p, want) for i, p, s, e, want in tasks}
        for fu in as_completed(futs):
            i, p, want = futs[fu]
            try:
                _, got = fu.result()
                print('part', i, got, '/', want, flush=True)
            except Exception as e:
                print('FAIL part', i, repr(e), flush=True)
    # verify
    ok = all(os.path.exists(os.path.join(d, base + f'.part{i:02d}')) and
             os.path.getsize(os.path.join(d, base + f'.part{i:02d}')) ==
             (min((i+1)*chunk, total) - i*chunk) for i in range(nparts))
    print('parts complete?', ok, flush=True)
    if not ok:
        return False
    out = os.path.join(d, base)
    tmp = out + '.tmp'
    with open(tmp, 'wb') as o:
        for i in range(nparts):
            with open(os.path.join(d, base + f'.part{i:02d}'), 'rb') as f:
                while True:
                    b = f.read(1024*1024)
                    if not b: break
                    o.write(b)
    os.replace(tmp, out)
    print('WROTE', out, os.path.getsize(out), 'expected', total, flush=True)
    return True

jobs = [
    (r'D:\lab-task\01_DATA_DOWNLOAD\data\downloads\193_Fabales_Fabaceae(Ammopiptanthus nanus)',
     'https://s3.ap-northeast-1.wasabisys.com/gigadb-datasets/live/pub/10.5524/100001_101000/100466/final.genome.fasta',
     'final.genome.fasta', 32, 26063992, 834047741, 26),
    (r'D:\lab-task\01_DATA_DOWNLOAD\data\downloads\1629_Fabales_Fabaceae(Dalbergia odorifera)',
     'https://s3.ap-northeast-1.wasabisys.com/gigadb-datasets/live/pub/10.5524/100001_101000/100760/Dod.genome.chr.fa',
     'Dod.genome.chr.fa', 32, 19946293, 638281368, None),
]
for job in jobs:
    try:
        run_job(*job)
    except Exception as e:
        print('JOBFAIL', repr(e), flush=True)
print('DONE')
