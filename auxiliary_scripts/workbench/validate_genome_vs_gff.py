# -*- coding: utf-8 -*-
"""Validate downloaded genome FASTA against GFF seqids."""
import gzip
import os
import sys

CASES = [
    (r'D:\lab-task\01_DATA_DOWNLOAD\data\downloads\4289_Alismatales_Araceae(Pinellia pedatisecta)',
     'Pinellia_pedatisecta.genome.fasta', 'Pinellia_pedatisecta.gff.gz'),
    (r'D:\lab-task\01_DATA_DOWNLOAD\data\downloads\4309_Alismatales_Araceae(Pistia stratiotes)',
     'Pstratiotes_genome.fasta', 'Pistia_stratiotes.gff.gz'),
    (r'D:\lab-task\01_DATA_DOWNLOAD\data\downloads\612_Fabales_Fabaceae(Bauhinia purpurea)',
     'B_purpurea.genome.fasta', 'B_purpurea.rename.gff'),
]


def gff_seqids(path, limit=None):
    ids = set()
    opener = gzip.open if path.lower().endswith('.gz') else open
    with opener(path, 'rt', encoding='utf-8', errors='replace') as fh:
        for line in fh:
            if line.startswith('#'):
                continue
            parts = line.rstrip('\n').split('\t')
            if len(parts) >= 5:
                ids.add(parts[0])
    return ids


def fasta_stats(path):
    n = 0
    total = 0
    ids = []
    opener = gzip.open if path.lower().endswith('.gz') else open
    with opener(path, 'rt', encoding='utf-8', errors='replace') as fh:
        for line in fh:
            if line.startswith('>'):
                n += 1
                ids.append(line[1:].split()[0])
            else:
                total += len(line.strip())
    return n, total, ids


for root, fa, gff in CASES:
    fpath = os.path.join(root, fa)
    gpath = os.path.join(root, gff)
    print('###', root, flush=True)
    n, total, ids = fasta_stats(fpath)
    gids = gff_seqids(gpath)
    missing = gids - set(ids)
    print('fasta_headers=%d total_bp=%d gff_seqids=%d missing_in_fasta=%d' % (n, total, len(gids), len(missing)), flush=True)
    print('first_ids=%s' % ','.join(ids[:3]), flush=True)
    if missing:
        print('missing_examples=%s' % ','.join(sorted(missing)[:5]), flush=True)
