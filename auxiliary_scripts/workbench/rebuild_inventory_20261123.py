# -*- coding: utf-8 -*-
"""Rebuild download_inventory.tsv from actual files after quarantine."""
import csv, os, shutil, datetime

INV = r'D:\lab-task\01_DATA_DOWNLOAD\resources\download_inventory.tsv'
AUD = r'D:\lab-task\07_REPORTS\data_completeness_audit_20261123.tsv'
BASE = r'D:\lab-task\01_DATA_DOWNLOAD\data\downloads'
BK = r'D:\lab-task\01_DATA_DOWNLOAD\resources\_backup'


def main():
    os.makedirs(BK, exist_ok=True)
    stamp = datetime.date.today().strftime('%Y%m%d')
    shutil.copy2(INV, os.path.join(BK, f'download_inventory_{stamp}_before_rebuild.tsv'))

    inv = list(csv.DictReader(open(INV, encoding='utf-8-sig'), delimiter='\t'))
    aud = {r['showid']: r for r in csv.DictReader(open(AUD, encoding='utf-8-sig'), delimiter='\t')}
    changed = 0
    for r in inv:
        a = aud.get(r['showid'])
        if not a:
            continue
        d = os.path.join(BASE, a['dir']) if a['dir'] else ''
        old = {k: r.get(k, '') for k in ('genome', 'gff', 'cds', 'pep')}
        for role in ('genome', 'gff', 'cds', 'pep'):
            rel = a.get(role + '_file', '')
            new = rel.replace('\\', '/') if rel else ''
            if new != old[role]:
                changed += 1
            r[role] = new
        # keep optional roles only if files still exist
        for role in ('rna', 'gbff', 'gtf'):
            vals = []
            for cand in (r.get(role) or '').split('|'):
                cand = cand.strip()
                if cand and d and os.path.exists(os.path.join(d, cand.replace('/', os.sep))):
                    vals.append(cand)
            r[role] = '|'.join(vals)
    with open(INV, 'w', encoding='utf-8', newline='') as f:
        w = csv.DictWriter(f, fieldnames=list(inv[0].keys()), delimiter='\t')
        w.writeheader()
        w.writerows(inv)
    print('changed cells:', changed, 'rows:', len(inv))


if __name__ == '__main__':
    main()
