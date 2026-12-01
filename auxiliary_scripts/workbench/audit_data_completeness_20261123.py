# -*- coding: utf-8 -*-
"""Audit raw-data completeness under 01_DATA_DOWNLOAD/data/downloads vs download_inventory.tsv."""
import csv, os, gzip, glob, io, sys

BASE = r'D:\lab-task\01_DATA_DOWNLOAD\data\downloads'
INV = r'D:\lab-task\01_DATA_DOWNLOAD\resources\download_inventory.tsv'
OUT = r'D:\lab-task\07_REPORTS\data_completeness_audit_20261123.tsv'
ROLES = ['gff', 'genome', 'cds', 'pep', 'rna', 'gbff', 'gtf']


def is_gz(path):
    try:
        with open(path, 'rb') as f:
            b = f.read(2)
        return b == b'\x1f\x8b'
    except Exception:
        return False


def gz_head(path, n=40):
    try:
        op = gzip.open if is_gz(path) else open
        with op(path, 'rt', encoding='utf-8', errors='ignore') as f:
            return [next(f, '') for _ in range(n)]
    except Exception:
        return []


def gff_stats(path):
    """Return (seqids, genes) by streaming; only for files small enough."""
    seqids, genes = set(), 0
    try:
        op = gzip.open if is_gz(path) else open
        with op(path, 'rt', encoding='utf-8', errors='ignore') as f:
            for line in f:
                if line.startswith('#'):
                    continue
                p = line.split('\t')
                if len(p) >= 3:
                    seqids.add(p[0])
                    if p[2] == 'gene':
                        genes += 1
    except Exception:
        return None, None
    return len(seqids), genes


def genome_is_organelle(path):
    if os.path.getsize(path) < 5 * 1024 * 1024:
        return True, 'small(<5MB)'
    heads = gz_head(path, 20)
    texts = ''.join(heads)
    if 'Chloroplast' in texts or 'Mitochondrion' in texts:
        # only organelle if no big nuclear headers appear
        nuc = sum(1 for h in heads if h.startswith('>') and 'Chloroplast' not in h and 'Mitochondrion' not in h)
        if nuc == 0:
            return True, 'organelle_header'
    return False, ''


def pick(cands, role):
    """cands: list of existing files. Return (best, organelle_flag, note)."""
    if not cands:
        return None, False, ''
    best = None
    for p in cands:
        if best is None or os.path.getsize(p) > os.path.getsize(best):
            best = p
    if role == 'genome':
        org, why = genome_is_organelle(best)
        return best, org, why
    if role == 'gff':
        size = os.path.getsize(best)
        if size < 1024 * 1024:
            seqn, gene = gff_stats(best)
            if seqn is not None and seqn <= 2 and (gene or 0) < 1000:
                return best, True, f'seqs={seqn},genes={gene}'
        return best, False, ''
    return best, False, ''


def main():
    rows = list(csv.DictReader(open(INV, encoding='utf-8-sig'), delimiter='\t'))
    dirs = [d for d in os.listdir(BASE) if os.path.isdir(os.path.join(BASE, d))]
    show2dir = {}
    for showid in [r['showid'] for r in rows]:
        hit = [d for d in dirs if d.startswith(showid + '_')]
        show2dir[showid] = os.path.join(BASE, hit[0]) if hit else None

    out_rows = []
    status_count = {}
    for r in rows:
        showid, code, species = r['showid'], r['species_code'], r['Species']
        d = show2dir[showid]
        rec = {'showid': showid, 'code': code, 'species': species,
               'dir': os.path.relpath(d, BASE) if d else '',
               'genome': '', 'gff': '', 'cds': '', 'pep': '', 'rna': '', 'gbff': '', 'gtf': '',
               'status': '', 'missing': '', 'notes': ''}
        flags = {}
        notes = []
        for role in ROLES:
            v = (r.get(role) or '').strip()
            existing = []
            if d and v:
                for cand in v.split('|'):
                    cand = cand.strip()
                    if not cand:
                        continue
                    p = os.path.join(d, cand.replace('/', os.sep))
                    if os.path.exists(p) and os.path.getsize(p) > 0:
                        existing.append(p)
            best, org, why = pick(existing, role)
            flags[role] = {'path': best, 'org': org, 'n': len(existing)}
            rec[role] = ('OK' if (best and not org) else ('ORGANELLE' if best else 'MISSING'))
            if org:
                notes.append(f'{role}:organelle({why})')
            if best and os.path.getsize(best) < 50 * 1024 and role in ('cds', 'pep', 'gff'):
                notes.append(f'{role}:tiny({os.path.getsize(best)}B)')
        g = flags['genome']['path'] and not flags['genome']['org']
        gff = flags['gff']['path'] and not flags['gff']['org']
        cds = bool(flags['cds']['path'])
        pep = bool(flags['pep']['path'])
        n_core = sum([bool(g), bool(gff), bool(cds), bool(pep)])
        if not d:
            status = 'no_directory'
        elif g and gff and cds and pep:
            status = 'complete'
        elif gff and cds and pep:
            status = 'annotation_only'
        elif g and not (gff or cds or pep):
            status = 'genome_only'
        elif g and (gff or cds or pep):
            status = 'partial'
        elif flags['gff']['org'] or flags['genome']['org']:
            status = 'organelle_only'
        elif not any(flags[x]['path'] for x in ROLES):
            status = 'empty'
        else:
            status = 'partial'
        rec['status'] = status
        miss = [x for x in ('genome', 'gff', 'cds', 'pep') if not (flags[x]['path'] and not flags[x]['org'])]
        rec['missing'] = '|'.join(miss)
        rec['notes'] = ';'.join(notes)
        status_count[status] = status_count.get(status, 0) + 1
        out_rows.append(rec)

    with open(OUT, 'w', encoding='utf-8', newline='') as f:
        w = csv.DictWriter(f, fieldnames=list(out_rows[0].keys()), delimiter='\t')
        w.writeheader()
        w.writerows(out_rows)

    print('total species:', len(rows))
    print('dirs found:', len(dirs), 'no dir:', sum(1 for r in out_rows if not r['dir']))
    for k, v in sorted(status_count.items(), key=lambda x: -x[1]):
        print(f'{k}: {v}')
    print('\n== lists ==')
    for k in sorted(status_count):
        items = [f"{r['code']}({r['showid']})[{r['missing']}]" for r in out_rows if r['status'] == k]
        print(f'\n[{k}] {len(items)}')
        print(', '.join(items))
    print('\nOUT:', OUT)


if __name__ == '__main__':
    main()
