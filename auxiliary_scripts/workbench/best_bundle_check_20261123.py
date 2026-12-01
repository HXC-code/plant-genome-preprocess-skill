# -*- coding: utf-8 -*-
"""Find the best same-directory genome+GFF bundle for suspect species."""
import csv
import gzip
import os
import sys

BASE = r'D:\lab-task\01_DATA_DOWNLOAD\data\downloads'
AUDIT = r'D:\lab-task\07_REPORTS\data_completeness_audit_20261123.tsv'


def open_text(path):
    if path.lower().endswith('.gz'):
        return gzip.open(path, 'rt', encoding='utf-8', errors='replace')
    return open(path, encoding='utf-8', errors='replace')


def fasta_ids(path):
    ids = set()
    with open_text(path) as handle:
        for line in handle:
            if line.startswith('>'):
                ids.add(line[1:].split()[0])
    return ids


def gff_ids(path):
    ids = set()
    with open_text(path) as handle:
        for line in handle:
            if line.startswith('#') or not line.strip():
                continue
            ids.add(line.split('\t', 1)[0])
    return ids


def classify(name):
    low = name.lower()
    if any(x in low for x in ('cds', 'pep', 'protein', 'faa', 'rna', 'gff', 'gtf', 'gbff')):
        return None
    if low.endswith(('.fa', '.fasta', '.fna', '.fa.gz', '.fasta.gz', '.fna.gz')):
        return 'genome'
    return None


def main():
    ids = sys.argv[1:]
    with open(AUDIT, encoding='utf-8-sig', newline='') as handle:
        audit = {r['showid']: r for r in csv.DictReader(handle, delimiter='\t')}
    for sid in ids:
        row = audit[sid]
        root = os.path.join(BASE, row['dir'])
        genomes, gffs, cds, pep = [], [], [], []
        for cur, _dirs, files in os.walk(root):
            for name in files:
                full = os.path.join(cur, name)
                low = name.lower()
                if classify(name) == 'genome':
                    genomes.append(full)
                elif 'gff' in low and low.endswith(('.gz', '.gff', '.gff3')):
                    gffs.append(full)
                elif 'cds' in low:
                    cds.append(full)
                elif any(x in low for x in ('pep', 'protein', 'faa')):
                    pep.append(full)
        print('\n##', sid, row['Species'])
        print(' genomes:', len(genomes), 'gffs:', len(gffs), 'cds:', len(cds), 'pep:', len(pep))
        results = []
        gff_cache = {}
        for g in gffs:
            try:
                gset = gff_ids(g)
            except Exception as exc:
                print('  gff read fail', g, exc)
                continue
            gff_cache[g] = gset
        for genome in genomes:
            try:
                gset_fa = fasta_ids(genome)
            except Exception as exc:
                print('  fasta read fail', genome, exc)
                continue
            for g, gset in gff_cache.items():
                shared = len(gset_fa & gset)
                ratio = shared / len(gset) if gset else 0
                same_dir = os.path.dirname(genome) == os.path.dirname(g)
                results.append((ratio, shared, len(gset_fa), len(gset), same_dir, genome, g))
        results.sort(key=lambda x: (x[0], x[1], x[4]), reverse=True)
        for ratio, shared, nfa, ngff, same_dir, genome, g in results[:5]:
            print('  ratio=%.3f shared=%d genome_ids=%d gff_ids=%d same_dir=%s' % (ratio, shared, nfa, ngff, same_dir))
            print('    genome:', os.path.relpath(genome, root))
            print('    gff   :', os.path.relpath(g, root))


if __name__ == '__main__':
    main()
