# -*- coding: utf-8 -*-
import os, requests, threading, time, sys, json

URLS = {
 '2986': ('https://ftp.ebi.ac.uk/pub/ensemblorganisms/GCA/946/800/305/1/ensembl/2024_02/genome/unmasked.fa.bgz',
          r'D:\lab-task\01_DATA_DOWNLOAD\data\downloads\2986_Fabales_Fabaceae(Medicago arabica)\ensembl_unmasked.fa.bgz'),
 '2989': ('https://ftp.ebi.ac.uk/pub/ensemblorganisms/GCA/958/299/785/1/ensembl/2024_02/genome/unmasked.fa.bgz',
          r'D:\lab-task\01_DATA_DOWNLOAD\data\downloads\2989_Fabales_Fabaceae(Medicago lupulina)\ensembl_unmasked.fa.bgz'),
}
N = 16
lock = threading.Lock()
done = [0]

def head_size(url):
    r = requests.head(url, timeout=60)
    return int(r.headers['content-length'])

def worker(url, path, idx, start, end, total):
    part = path + '.part%02d' % idx
    pos = start
    while pos <= end:
        try:
            r = requests.get(url, headers={'Range': 'bytes=%d-%d' % (pos, end)}, stream=True, timeout=(20, 180))
            if r.status_code != 206:
                raise RuntimeError('range status %s' % r.status_code)
            with open(part, 'ab') as f:
                for b in r.iter_content(512*1024):
                    if b:
                        f.write(b); pos += len(b)
            break
        except Exception as e:
            print('chunk %d retry at %d: %s' % (idx, pos, repr(e)[:80]), flush=True)
            time.sleep(3)
    with lock:
        done[0] += 1
        print('chunk done', idx, done[0], '/', N, flush=True)

def dl(sid):
    url, out = URLS[sid]
    total = head_size(url)
    print(sid, 'size', total, flush=True)
    # clean old outputs
    for f in [out, out+'.tmp']:
        if os.path.exists(f): os.remove(f)
    for f in [out+'.part%02d' % i for i in range(N)]:
        if os.path.exists(f): os.remove(f)
    chunk = (total + N - 1)//N
    threads=[]
    for i in range(N):
        s = i*chunk; e = min(total-1, (i+1)*chunk-1)
        t = threading.Thread(target=worker, args=(url, out, i, s, e, total)); t.start(); threads.append(t)
    for t in threads: t.join()
    with open(out,'wb') as fo:
        for i in range(N):
            part = out+'.part%02d' % i
            with open(part,'rb') as fi: fo.write(fi.read())
            os.remove(part)
    got = os.path.getsize(out)
    print('ASSEMBLED', sid, got, 'expected', total, 'OK' if got==total else 'MISMATCH', flush=True)
    if got != total: raise RuntimeError('size mismatch')

for sid in ('2986','2989'):
    dl(sid)
print('DONE')
