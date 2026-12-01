# -*- coding: utf-8 -*-
"""Detect organelle-only / truncated-junk file sets under downloads. Report only (no deletion)."""
import os, gzip, re, json

BASE = r'D:\lab-task\01_DATA_DOWNLOAD\data\downloads'
OUT = r'D:\lab-task\90_WORKBENCH\organelle_junk_candidates.tsv'

ROLE_RE = re.compile(r'^(.*?)[._](genome|genomic|cds|CDS|protein|Protein|rna|RNA|gff|gff3|gtf|gbff)', re.I)


def prefix_of(name):
    m = ROLE_RE.match(name)
    if m:
        return m.group(1)
    # fallback: cut at first dot
    return name.split('.')[0]


def gz_open(p):
    return gzip.open(p, 'rt', encoding='utf-8', errors='ignore') if p.lower().endswith('.gz') else open(p, 'rt', encoding='utf-8', errors='ignore')


def fasta_stats(p):
    """Return (n_headers, total_len, has_organelle_header) reading limited lines."""
    n, total, org = 0, 0, False
    try:
        with gz_open(p) as f:
            for i, line in enumerate(f):
                if i > 200000:
                    break
                if line.startswith('>'):
                    n += 1
                    if 'Chloroplast' in line or 'Mitochondrion' in line or 'Plastid' in line:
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
    if size < 5 * 1024**2:
        if org:
            return True, f'organelle({n}seq,{total}bp)'
        if n <= 2 and total < 2_000_000:
            return True, f'tiny({n}seq,{total}bp)'
        return True, f'small_file({size}B)'
    if org and n <= 3:
        return True, f'organelle_header({n}seq)'
    return False, ''


def main():
    rows = []
    for d in sorted(os.listdir(BASE)):
        dp = os.path.join(BASE, d)
        if not os.path.isdir(dp):
            continue
        files = [os.path.join(dp, f) for f in os.listdir(dp) if os.path.isfile(os.path.join(dp, f))]
        if not files:
            continue
        # find candidate junk genomes
        prefixes = {}
        for p in files:
            low = os.path.basename(p).lower()
            if not re.search(r'\.(fa|fasta|fna|fas)(\.gz)?$', low):
                continue
            junk, why = is_junk_genome(p)
            if junk:
                prefixes[prefix_of(os.path.basename(p))] = why
        # collect every file belonging to junk prefixes
        for p in files:
            name = os.path.basename(p)
            for pre, why in prefixes.items():
                if name.startswith(pre):
                    rows.append((d, name, os.path.getsize(p), pre, why))
                    break
    # dedupe
    seen = set()
    uniq = []
    for r in rows:
        if r[1] not in seen:
            seen.add(r[1])
            uniq.append(r)
    with open(OUT, 'w', encoding='utf-8', newline='') as f:
        f.write('dir\tfile\tsize\tprefix\treason\n')
        for r in uniq:
            f.write(f'{r[0]}\t{r[1]}\t{r[2]}\t{r[3]}\t{r[4]}\n')
    print('junk files:', len(uniq), 'size MB:', round(sum(r[2] for r in uniq) / 1024**2, 2))
    from collections import defaultdict
    g = defaultdict(list)
    for r in uniq:
        g[(r[0], r[3], r[4])].append(r[1])
    print('junk sets:', len(g))
    for (d, pre, why), fs in g.items():
        print(f'{d}\t{pre}\t{why}\t{len(fs)} files\t{",".join(fs)}')
    print('OUT', OUT)


if __name__ == '__main__':
    main()
