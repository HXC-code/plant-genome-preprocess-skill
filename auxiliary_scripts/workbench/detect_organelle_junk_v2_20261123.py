# -*- coding: utf-8 -*-
"""Detect organelle-only / truncated-junk file sets under downloads (recursive). Report only."""
import os, gzip, re

BASE = r'D:\lab-task\01_DATA_DOWNLOAD\data\downloads'
OUT = r'D:\lab-task\90_WORKBENCH\organelle_junk_candidates.tsv'
ROLE_RE = re.compile(r'^(.*?)[._](genome|genomic|cds|CDS|protein|Protein|rna|RNA|gff|gff3|gtf|gbff)', re.I)
SKIP = ('cds', 'protein', 'pep', 'rna', 'gff', 'gtf', 'gbff', 'annotation')


def prefix_of(name):
    m = ROLE_RE.match(name)
    return m.group(1) if m else name.split('.')[0]


def gz_open(p):
    return gzip.open(p, 'rt', encoding='utf-8', errors='ignore') if p.lower().endswith('.gz') else open(p, 'rt', encoding='utf-8', errors='ignore')


def fasta_stats(p):
    n, total, org = 0, 0, False
    try:
        with gz_open(p) as f:
            for i, line in enumerate(f):
                if i > 200000:
                    break
                if line.startswith('>'):
                    n += 1
                    if any(k in line for k in ('Chloroplast', 'Mitochondrion', 'Plastid')):
                        org = True
                elif line.strip():
                    total += len(line.strip())
    except Exception:
        return None
    return n, total, org


def is_junk_genome(p):
    size = os.path.getsize(p)
    st = fasta_stats(p)
    if st is None:
        return True, 'unreadable'
    n, total, org = st
    if org and n <= 3:
        return True, f'organelle_header({n}seq,{total}bp)'
    if size < 5 * 1024**2:
        if n == 0:
            return True, 'not_fasta'
        if n <= 2 and total < 2_000_000:
            return True, f'tiny({n}seq,{total}bp)'
        return True, f'small_file({size}B)'
    return False, ''


def main():
    sets = []  # (dir, prefix, why, files)
    for d in sorted(os.listdir(BASE)):
        dp = os.path.join(BASE, d)
        if not os.path.isdir(dp):
            continue
        files = []
        for root, _, fs in os.walk(dp):
            for f in fs:
                files.append(os.path.join(root, f))
        if not files:
            continue
        prefixes = {}
        for p in files:
            name = os.path.basename(p).lower()
            if any(k in name for k in SKIP):
                continue
            if not re.search(r'\.(fa|fasta|fna|fas)(\.gz)?$', name):
                continue
            junk, why = is_junk_genome(p)
            if junk:
                prefixes[prefix_of(os.path.basename(p))] = why
        for pre, why in prefixes.items():
            members = [p for p in files if os.path.basename(p).startswith(pre)]
            # safety: do not delete a set that contains big nuclear files
            if sum(os.path.getsize(x) for x in members) > 20 * 1024**2:
                continue
            sets.append((d, pre, why, members))
    with open(OUT, 'w', encoding='utf-8', newline='') as f:
        f.write('dir\tprefix\treason\tn_files\ttotal_MB\tfiles\n')
        for d, pre, why, members in sets:
            f.write(f'{d}\t{pre}\t{why}\t{len(members)}\t{sum(os.path.getsize(x) for x in members)/1024**2:.3f}\t'
                    + '|'.join(os.path.relpath(x, os.path.join(BASE, d)) for x in members) + '\n')
    print('sets:', len(sets), 'files:', sum(len(s[3]) for s in sets),
          'MB:', round(sum(os.path.getsize(x) for s in sets for x in s[3]) / 1024**2, 2))
    for d, pre, why, members in sets:
        print(f'{d}\t{pre}\t{why}\t{len(members)}f\t' + ','.join(os.path.basename(x) for x in members))


if __name__ == '__main__':
    main()
