# -*- coding: utf-8 -*-
import os, requests, time

jobs = [
    (r'D:\lab-task\01_DATA_DOWNLOAD\data\downloads\193_Fabales_Fabaceae(Ammopiptanthus nanus)',
     'https://s3.ap-northeast-1.wasabisys.com/gigadb-datasets/live/pub/10.5524/100001_101000/100466/final.genome.fasta',
     'final.genome.fasta', 32, 26063992),
    (r'D:\lab-task\01_DATA_DOWNLOAD\data\downloads\1629_Fabales_Fabaceae(Dalbergia odorifera)',
     'https://s3.ap-northeast-1.wasabisys.com/gigadb-datasets/live/pub/10.5524/100001_101000/100760/Dod.genome.chr.fa',
     'Dod.genome.chr.fa', 32, 19946293),
]

for d, url, base, nparts, chunk in jobs:
    total = os.path.getsize(os.path.join(d, base + '.part00')) * nparts - 3  # not reliable; recompute from remote? use last part
    # expected total is chunk*(n-1)+last actual size from existing part31
    last = os.path.getsize(os.path.join(d, base + '.part%02d' % (nparts - 1)))
    total = chunk * (nparts - 1) + last
    print('JOB', base, 'expected', total)
    for i in range(nparts):
        p = os.path.join(d, base + '.part%02d' % i)
        want = chunk if i < nparts - 1 else last
        have = os.path.getsize(p) if os.path.exists(p) else 0
        if have == want:
            continue
        print('fill part', i, have, '/', want, flush=True)
        while have < want:
            end = want - 1
            headers = {'Range': 'bytes=%d-%d' % (have, end)}
            try:
                with requests.get(url, headers=headers, stream=True, timeout=(30, 300)) as r:
                    if r.status_code not in (200, 206):
                        print('status', r.status_code); time.sleep(2); continue
                    mode = 'ab' if have and r.status_code == 206 else 'wb'
                    with open(p, mode) as f:
                        for b in r.iter_content(1024 * 1024):
                            if b:
                                f.write(b); have += len(b)
                                if have >= want: break
                print('part', i, 'now', have, flush=True)
            except Exception as e:
                print('ERR part', i, repr(e), flush=True); time.sleep(2)
    # concatenate
    out = os.path.join(d, base)
    with open(out, 'wb') as o:
        for i in range(nparts):
            p = os.path.join(d, base + '.part%02d' % i)
            with open(p, 'rb') as f:
                while True:
                    b = f.read(1024 * 1024)
                    if not b: break
                    o.write(b)
    print('WROTE', out, os.path.getsize(out), 'expected', total, flush=True)
print('DONE')
