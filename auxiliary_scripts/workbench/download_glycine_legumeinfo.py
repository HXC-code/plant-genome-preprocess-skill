# -*- coding: utf-8 -*-
import os, requests, re, time

items = [
    ('2181', 'Glycine cyrtoloba', 'cyrtoloba', 'G1267.gnm1.YWW6', 'G1267.gnm1.ann1.HRFD', 'glycy.G1267.gnm1.YWW6.genome_main.fna.gz', 'glycy.G1267.gnm1.ann1.HRFD'),
    ('2182', 'Glycine dolichocarpa', 'dolichocarpa', 'G1134.gnm1.PP7B', 'G1134.gnm1.ann1.4BJM', 'glydo.G1134.gnm1.PP7B.genome_main.fna.gz', 'glydo.G1134.gnm1.ann1.4BJM'),
    ('2222', 'Glycine syndetika', 'syndetika', 'G1300.gnm1.C11H', 'G1300.gnm1.ann1.RRK6', 'glysy.G1300.gnm1.C11H.genome_main.fna.gz', 'glysy.G1300.gnm1.ann1.RRK6'),
    ('2223', 'Glycine tomentella', 'D3-tomentella', 'G1403.gnm1.CL6K', 'G1403.gnm1.ann1.XNZQ', 'glyd3.G1403.gnm1.CL6K.genome_main.fna.gz', 'glyd3.G1403.gnm1.ann1.XNZQ'),
]

root = r'D:\lab-task\01_DATA_DOWNLOAD\data\downloads'

def get(url, out):
    pos = os.path.getsize(out) if os.path.exists(out) else 0
    for attempt in range(6):
        headers = {'Range': 'bytes=%d-' % pos} if pos else {}
        try:
            with requests.get(url, headers=headers, stream=True, timeout=(30, 600)) as r:
                print(url.split('/')[-1], 'status', r.status_code, 'pos', pos, flush=True)
                if r.status_code not in (200, 206):
                    time.sleep(3); continue
                mode = 'ab' if pos and r.status_code == 206 else 'wb'
                with open(out, mode) as f:
                    for chunk in r.iter_content(1024 * 1024):
                        if chunk: f.write(chunk)
            print('done', out, os.path.getsize(out), flush=True)
            return True
        except Exception as e:
            print('ERR', repr(e), flush=True); time.sleep(5)
    return False

for sid, sp, slug, gacc, aacc, gfile, aprefix in items:
    d = os.path.join(root, '%s_Fabales_Fabaceae(%s)' % (sid, sp))
    os.makedirs(d, exist_ok=True)
    gurl = 'https://data.legumeinfo.org/Glycine/%s/genomes/%s/%s' % (slug, gacc, gfile)
    get(gurl, os.path.join(d, gfile))
    for suffix in ['gene_models_main.gff3.gz', 'cds.fna.gz', 'protein.faa.gz']:
        fn = '%s.%s' % (aprefix, suffix)
        aurl = 'https://data.legumeinfo.org/Glycine/%s/annotations/%s/%s' % (slug, aacc, fn)
        get(aurl, os.path.join(d, fn))
print('ALL DONE', flush=True)
