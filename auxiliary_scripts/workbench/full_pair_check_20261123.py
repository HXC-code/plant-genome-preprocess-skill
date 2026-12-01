# -*- coding: utf-8 -*-
"""Full seqid overlap check for suspect species + manual bundles."""
import csv, os, gzip, re

BASE = r'D:\lab-task\01_DATA_DOWNLOAD\data\downloads'
VAL = r'D:\lab-task\07_REPORTS\annotation_validity_20261123.tsv'


def gz_open(p):
    return gzip.open(p, 'rt', encoding='utf-8', errors='ignore') if p.lower().endswith('.gz') else open(p, 'rt', encoding='utf-8', errors='ignore')


def norm(x):
    x = x.lower().strip()
    x = re.sub(r'^(chr|chromosome|scaffold|contig)[_\-]?', '', x)
    x = re.sub(r'\.\d+$', '', x)
    return x.lstrip('0')


def genome_ids(p, limit=3000):
    s = set()
    try:
        with gz_open(p) as f:
            for line in f:
                if line.startswith('>'):
                    s.add(norm(line[1:].split()[0]))
                    if len(s) >= limit:
                        break
    except Exception:
        pass
    return s


def gff_ids(p, limit=3000):
    s = set()
    try:
        with gz_open(p) as f:
            for line in f:
                if line.startswith('#') or not line.strip():
                    continue
                parts = line.split('\t')
                if len(parts) >= 3:
                    s.add(norm(parts[0]))
                    if len(s) >= limit:
                        break
    except Exception:
        pass
    return s


def check(g, a):
    gi, ai = genome_ids(g), gff_ids(a)
    return len(gi & ai), len(gi), len(ai)


rows = list(csv.DictReader(open(VAL, encoding='utf-8-sig'), delimiter='\t'))
for r in rows:
    if r['status'] != 'complete_suspect':
        continue
    d = os.path.join(BASE, r['dir'])
    g = os.path.join(d, r['genome']) if r['genome'] else ''
    a = os.path.join(d, r['gff']) if r['gff'] else ''
    inter, gn, an = check(g, a) if g and a else (0, 0, 0)
    # manual bundle check
    m = os.path.join(d, 'manual_annotation')
    mg = ma = ''
    if os.path.isdir(m):
        gfs = [f for f in os.listdir(m) if re.search(r'\.(fa|fasta|fna)(\.gz)?$', f.lower()) and 'cds' not in f.lower()]
        afs = [f for f in os.listdir(m) if '.gff' in f.lower()]
        if gfs:
            mg = os.path.join(m, gfs[0])
        if afs:
            ma = os.path.join(m, afs[0])
    mi = mn = man = 0
    if mg and ma:
        mi, mn, man = check(mg, ma)
    print(f"{r['code']}({r['showid']})\ttop: inter={inter} genome={gn} gff={an}\tmanual: inter={mi} genome={mn} gff={man}")
