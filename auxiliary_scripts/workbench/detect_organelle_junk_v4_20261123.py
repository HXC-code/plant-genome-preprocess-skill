# -*- coding: utf-8 -*-
"""Detect organelle-only / viral / truncated-junk file sets (strict, final)."""
import os, gzip, re

BASE = r'D:\lab-task\01_DATA_DOWNLOAD\data\downloads'
OUT = r'D:\lab-task\90_WORKBENCH\organelle_junk_candidates.tsv'
ROLE_RE = re.compile(r'^(.*?)[._](genome|genomic|cds|CDS|protein|Protein|rna|RNA|gff|gff3|gtf|gbff)', re.I)
SKIP = ('cds', 'protein', 'pep', 'rna', 'gff', 'gtf', 'gbff', 'annotation', 'pro.fa', '.pro.',
        'multialignment', 'singlecopy', 'ortholog', 'og00')


def prefix_of(name):
    m = ROLE_RE.match(name)
    return m.group(1) if m else name.split('.')[0]


def gz_open(p):
    return gzip.open(p, 'rt', encoding='utf-8', errors='ignore') if p.lower().endswith('.gz') else open(p, 'rt', encoding='utf-8', errors='ignore')


def fasta_stats(p):
    n, total, org, virus = 0, 0, False, False
    try:
        with gz_open(p) as f:
            for i, line in enumerate(f):
                if i > 200000:
                    break
                if line.startswith('>'):
                    n += 1
                    if any(k in line for k in ('Chloroplast', 'Mitochondrion', 'Plastid')):
                        org = True
                    if 'virus' in line.lower() or 'viral' in line.lower():
                        virus = True
                elif line.strip():
                    total += len(line.strip())
    except Exception:
        return None
    return n, total, org, virus


def junk_reason(p):
    size = os.path.getsize(p)
    st = fasta_stats(p)
    if st is None:
        return 'unreadable'
    n, total, org, virus = st
    if org and n <= 3:
        return f'organelle_header({n}seq,{total}bp)'
    if virus and total < 1_000_000:
        return f'viral({n}seq,{total}bp)'
    if n == 0:
        return 'not_fasta'
    if n <= 2 and total < 2_000_000:
        return f'tiny({n}seq,{total}bp)'
    return ''


def main():
    sets = []
    for d in sorted(os.listdir(BASE)):
        dp = os.path.join(BASE, d)
        if not os.path.isdir(dp):
            continue
        files = [os.path.join(r, f) for r, _, fs in os.walk(dp) for f in fs]
        prefixes = {}
        for p in files:
            name = os.path.basename(p).lower()
            if name.startswith('og') or any(k in name for k in SKIP):
                continue
            if not re.search(r'\.(fa|fasta|fna|fas)(\.gz)?$', name):
                continue
            why = junk_reason(p)
            if why:
                prefixes[prefix_of(os.path.basename(p))] = why
        for pre, why in prefixes.items():
            members = [p for p in files if os.path.basename(p).startswith(pre)]
            total = sum(os.path.getsize(x) for x in members)
            if total > 20 * 1024**2:
                continue
            sets.append((d, pre, why, members, total))
    with open(OUT, 'w', encoding='utf-8', newline='') as f:
        f.write('dir\tprefix\treason\tn_files\ttotal_MB\tfiles\n')
        for d, pre, why, members, total in sets:
            f.write(f'{d}\t{pre}\t{why}\t{len(members)}\t{total/1024**2:.3f}\t'
                    + '|'.join(os.path.relpath(x, os.path.join(BASE, d)) for x in members) + '\n')
    print('sets:', len(sets), 'files:', sum(len(s[3]) for s in sets),
          'MB:', round(sum(s[4] for s in sets) / 1024**2, 2))
    for d, pre, why, members, total in sets:
        print(f'{d}\t{pre}\t{why}\t{len(members)}f\t' + ','.join(os.path.basename(x) for x in members))


if __name__ == '__main__':
    main()
