# -*- coding: utf-8 -*-
import os, subprocess

items = [
    ('2181', 'Glycine cyrtoloba', 'cyrtoloba', 'G1267.gnm1.YWW6', 'G1267.gnm1.ann1.HRFD', 'glycy.G1267.gnm1.YWW6.genome_main.fna.gz', 'glycy.G1267.gnm1.ann1.HRFD'),
    ('2182', 'Glycine dolichocarpa', 'dolichocarpa', 'G1134.gnm1.PP7B', 'G1134.gnm1.ann1.4BJM', 'glydo.G1134.gnm1.PP7B.genome_main.fna.gz', 'glydo.G1134.gnm1.ann1.4BJM'),
    ('2222', 'Glycine syndetika', 'syndetika', 'G1300.gnm1.C11H', 'G1300.gnm1.ann1.RRK6', 'glysy.G1300.gnm1.C11H.genome_main.fna.gz', 'glysy.G1300.gnm1.ann1.RRK6'),
    ('2223', 'Glycine tomentella', 'D3-tomentella', 'G1403.gnm1.CL6K', 'G1403.gnm1.ann1.XNZQ', 'glyd3.G1403.gnm1.CL6K.genome_main.fna.gz', 'glyd3.G1403.gnm1.ann1.XNZQ'),
]
root = r'D:\lab-task\01_DATA_DOWNLOAD\data\downloads'

def curl(url, out):
    if os.path.exists(out) and os.path.getsize(out) == 0:
        os.remove(out)
    cmd = ['curl.exe', '--fail', '--location', '--retry', '10', '--retry-all-errors',
           '--retry-delay', '3', '--continue-at', '-', '--output', out, url]
    print('CURL', os.path.basename(out), flush=True)
    p = subprocess.run(cmd, capture_output=True, text=True)
    print('rc', p.returncode, 'size', os.path.getsize(out) if os.path.exists(out) else -1, p.stderr[-200:], flush=True)

for sid, sp, slug, gacc, aacc, gfile, aprefix in items:
    d = os.path.join(root, '%s_Fabales_Fabaceae(%s)' % (sid, sp))
    os.makedirs(d, exist_ok=True)
    gurl = 'https://data.legumeinfo.org/Glycine/%s/genomes/%s/%s' % (slug, gacc, gfile)
    curl(gurl, os.path.join(d, gfile))
    for suffix in ['gene_models_main.gff3.gz', 'cds.fna.gz', 'protein.faa.gz']:
        fn = '%s.%s' % (aprefix, suffix)
        aurl = 'https://data.legumeinfo.org/Glycine/%s/annotations/%s/%s' % (slug, aacc, fn)
        curl(aurl, os.path.join(d, fn))
print('ALL DONE', flush=True)
