# -*- coding: utf-8 -*-
"""Probe batch1 annotation bundles: gene/mRNA counts, CDS/PEP headers, seqids."""
import gzip
import os
import re
import sys
from collections import Counter

WORKLIST = r'D:\lab-task\07_REPORTS\problem_species_78_worklist_20261123.tsv'
OUT = r'D:\lab-task\07_REPORTS\batch1_annotation_probe_20261123.tsv'


def open_maybe_gz(path):
    if path.lower().endswith('.gz'):
        return gzip.open(path, 'rt', encoding='utf-8', errors='replace')
    return open(path, 'r', encoding='utf-8', errors='replace')


def count_fasta_headers(path):
    n = 0
    ids = []
    with open_maybe_gz(path) as fh:
        for line in fh:
            if line.startswith('>'):
                n += 1
                ids.append(line[1:].split()[0])
    return n, ids


def probe_gff(path):
    genes = set()
    mrnas = set()
    seqids = set()
    with open_maybe_gz(path) as fh:
        for line in fh:
            if not line or line.startswith('#'):
                continue
            parts = line.rstrip('\n').split('\t')
            if len(parts) == 5:
                # simple5: seqid, start, end, strand, transcript_id
                seqids.add(parts[0])
                mrnas.add(parts[4])
                continue
            if len(parts) < 9:
                continue
            seqids.add(parts[0])
            feat = parts[2]
            attrs = parts[8]
            if feat == 'gene':
                m = re.search(r'(?:^|;)ID=([^;]+)', attrs)
                if m:
                    genes.add(m.group(1))
            elif feat in ('mRNA', 'transcript'):
                m = re.search(r'(?:^|;)ID=([^;]+)', attrs)
                if m:
                    mrnas.add(m.group(1))
    return genes, mrnas, seqids


def main():
    rows = []
    with open(WORKLIST, encoding='utf-8') as fh:
        header = fh.readline().rstrip('\n').split('\t')
        for line in fh:
            parts = line.rstrip('\n').split('\t')
            if not parts or parts[0] != '1':
                continue
            d = dict(zip(header, parts))
            if d['showid'] == '193':
                continue
            root = d['root']
            gff = os.path.join(root, d['gff_file'])
            cds = os.path.join(root, d['cds_file'])
            pep = os.path.join(root, d['pep_file'])
            for p in (gff, cds, pep):
                if not os.path.exists(p):
                    rows.append([d['showid'], d['species'], 'MISSING', p, '', '', '', '', ''])
                    break
            else:
                gs, ms, ss = probe_gff(gff)
                g, m, s = len(gs), len(ms), len(ss)
                nc, cids = count_fasta_headers(cds)
                np, pids = count_fasta_headers(pep)
                cset = set(cids)
                pset = set(pids)
                # transcript IDs from CDS often have .1 suffix; allow exact/trim
                exact_c = len(ms & cset)
                trim_c = len(set(x.split('.')[0] for x in cids) & set(x.split('.')[0] for x in ms))
                exact_p = len(ms & pset)
                trim_p = len(set(x.split('.')[0] for x in pids) & set(x.split('.')[0] for x in ms))
                rows.append([d['showid'], d['species'], g, m, s, nc, np,
                             '%d/%d' % (exact_c, trim_c), '%d/%d' % (exact_p, trim_p)])
    with open(OUT, 'w', encoding='utf-8', newline='') as fh:
        fh.write('showid\tspecies\tgenes\tmrnas\tseqids\tcds_headers\tpep_headers\tmrna_in_cds(exact/trim)\tmrna_in_pep(exact/trim)\n')
        for r in rows:
            fh.write('\t'.join(str(x) for x in r) + '\n')
    print('written', OUT)
    for r in rows:
        print('\t'.join(str(x) for x in r))


if __name__ == '__main__':
    main()
