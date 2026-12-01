# -*- coding: utf-8 -*-
"""Scan actual files under data/downloads and classify roles (inventory-independent)."""
import csv, os, gzip, re

BASE = r'D:\lab-task\01_DATA_DOWNLOAD\data\downloads'
INV = r'D:\lab-task\01_DATA_DOWNLOAD\resources\download_inventory.tsv'
OUT = r'D:\lab-task\07_REPORTS\data_completeness_audit_20261123.tsv'

ROLE_ORDER = ['genome', 'gff', 'cds', 'pep']
MIN = {'genome': 5 * 1024**2, 'gff': 100 * 1024, 'cds': 100 * 1024, 'pep': 100 * 1024}


def gz_ok(p):
    if not p.lower().endswith('.gz'):
        return True
    try:
        with open(p, 'rb') as f:
            if f.read(2) != b'\x1f\x8b':
                return False
        with gzip.open(p, 'rb') as f:
            f.read(1024)
        return True
    except Exception:
        return False


def classify(name):
    n = name.lower()
    if n.endswith('.gbff') or '.gbff' in n:
        return 'gbff'
    if '.gtf' in n:
        return 'gtf'
    if '.gff' in n or '.gff3' in n:
        return 'gff'
    if 'cds' in n or 'coding' in n:
        return 'cds'
    if 'protein' in n or '.faa' in n or '.pep' in n or 'pep.fa' in n or '.pro.fa' in n or 'pro.fa' in n:
        return 'pep'
    if 'rna' in n or 'cdna' in n:
        return 'rna'
    if re.search(r'\.(fa|fasta|fna|fas)(\.gz)?$', n):
        return 'genome'
    return 'other'


def organelle(p):
    """Detect chloroplast/mitochondrion-only fasta or gff."""
    try:
        op = gzip.open if p.lower().endswith('.gz') else open
        with op(p, 'rt', encoding='utf-8', errors='ignore') as f:
            head = ''.join(next(f, '') for _ in range(30))
    except Exception:
        return False
    if 'Chloroplast' in head or 'Mitochondrion' in head:
        nuc = sum(1 for ln in head.splitlines() if ln.startswith('>') and 'Chloroplast' not in ln and 'Mitochondrion' not in ln)
        if nuc == 0:
            return True
    return False


def main():
    rows = list(csv.DictReader(open(INV, encoding='utf-8-sig'), delimiter='\t'))
    dirs = [d for d in os.listdir(BASE) if os.path.isdir(os.path.join(BASE, d))]
    show2dir = {}
    for r in rows:
        hit = [d for d in dirs if d.startswith(r['showid'] + '_')]
        show2dir[r['showid']] = hit[0] if hit else None

    out = []
    counts = {}
    for r in rows:
        dname = show2dir[r['showid']]
        rec = {k: r.get(k, '') for k in ('showid', 'species_code', 'Species')}
        rec['dir'] = dname or ''
        files = []
        if dname:
            for root, _, fs in os.walk(os.path.join(BASE, dname)):
                for fn in fs:
                    files.append(os.path.join(root, fn))
        picks = {}
        for role in ('genome', 'gff', 'cds', 'pep'):
            cands = [p for p in files if classify(os.path.basename(p)) == role and os.path.getsize(p) > 0]
            cands = [p for p in cands if gz_ok(p)]
            # prefer largest, nuclear
            good = []
            for p in cands:
                if os.path.getsize(p) < MIN[role]:
                    continue
                if role in ('genome', 'gff') and organelle(p):
                    continue
                good.append(p)
            picks[role] = max(good, key=os.path.getsize) if good else None
            rec[role] = 'OK' if picks[role] else ('MISSING' if not cands else 'INVALID(tiny/organelle)')
            rec['n_' + role] = len(cands)
        # status
        n_ok = sum(1 for x in ROLE_ORDER if picks[x])
        if not dname:
            status = 'no_directory'
        elif not files:
            status = 'empty_directory'
        elif n_ok == 4:
            status = 'complete'
        elif picks['gff'] and picks['cds'] and picks['pep']:
            status = 'annotation_only(no genome)'
        elif picks['genome'] and not any(picks[x] for x in ('gff', 'cds', 'pep')):
            status = 'genome_only'
        elif not any(picks[x] for x in ROLE_ORDER):
            if sum(int(rec['n_' + x]) for x in ROLE_ORDER) == 0:
                status = 'no_data(placeholder)'
            else:
                status = 'organelle_or_junk_only'
        else:
            status = 'partial(%d/4)' % n_ok
        rec['status'] = status
        rec['missing_core'] = '|'.join(x for x in ROLE_ORDER if not picks[x])
        rec['genome_file'] = os.path.relpath(picks['genome'], os.path.join(BASE, dname)) if picks['genome'] else ''
        rec['gff_file'] = os.path.relpath(picks['gff'], os.path.join(BASE, dname)) if picks['gff'] else ''
        rec['cds_file'] = os.path.relpath(picks['cds'], os.path.join(BASE, dname)) if picks['cds'] else ''
        rec['pep_file'] = os.path.relpath(picks['pep'], os.path.join(BASE, dname)) if picks['pep'] else ''
        counts[status] = counts.get(status, 0) + 1
        out.append(rec)

    keys = ['showid', 'species_code', 'Species', 'dir', 'status', 'genome', 'gff', 'cds', 'pep',
            'n_genome', 'n_gff', 'n_cds', 'n_pep', 'missing_core', 'genome_file', 'gff_file', 'cds_file', 'pep_file']
    with open(OUT, 'w', encoding='utf-8', newline='') as f:
        w = csv.DictWriter(f, fieldnames=keys, delimiter='\t')
        w.writeheader()
        w.writerows(out)

    print('total:', len(rows), 'with dir:', sum(1 for x in out if x['dir']))
    for k, v in sorted(counts.items(), key=lambda kv: -kv[1]):
        print(f'{k}: {v}')
    for k in sorted(counts):
        items = [f"{x['species_code']}({x['showid']})" for x in out if x['status'] == k]
        print(f'\n[{k}] {len(items)}\n' + ', '.join(items))
    print('\nOUT:', OUT)


if __name__ == '__main__':
    main()
