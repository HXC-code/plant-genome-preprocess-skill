# -*- coding: utf-8 -*-
"""Update download_inventory.tsv after species quarantine and bundle repair."""
import csv
import os
import shutil
import datetime

INV = r'D:\lab-task\01_DATA_DOWNLOAD\resources\download_inventory.tsv'
DISP = r'D:\lab-task\07_REPORTS\species_disposition_20261123.tsv'
BASE = r'D:\lab-task\01_DATA_DOWNLOAD\data\downloads'
BK = r'D:\lab-task\01_DATA_DOWNLOAD\resources\_backup'

CORE = ('genome', 'gff', 'cds', 'pep')
OPTIONAL = ('rna', 'gbff', 'gtf')


def main():
    os.makedirs(BK, exist_ok=True)
    stamp = datetime.datetime.now().strftime('%Y%m%d_%H%M%S')
    backup = os.path.join(BK, f'download_inventory_{stamp}_before_species_quarantine.tsv')
    shutil.copy2(INV, backup)

    with open(DISP, encoding='utf-8-sig', newline='') as handle:
        disp = {r['showid']: r for r in csv.DictReader(handle, delimiter='\t')}
    with open(INV, encoding='utf-8-sig', newline='') as handle:
        rows = list(csv.DictReader(handle, delimiter='\t'))
    fields = list(rows[0].keys())

    cleared = 0
    fixed = 0
    for row in rows:
        d = disp.get(row['showid'])
        if not d:
            continue
        if d['action'] == 'quarantine':
            for role in CORE + OPTIONAL:
                row[role] = ''
            cleared += 1
            continue
        if d['category'] == 'fixed_bundle':
            for role in CORE:
                row[role] = d['fix_' + role].replace('\\', '/')
            # optional roles: keep only files that still exist in the species dir
            root = os.path.join(BASE, d['dir'])
            for role in OPTIONAL:
                keep = []
                for cand in (row.get(role) or '').split('|'):
                    cand = cand.strip()
                    if cand and os.path.exists(os.path.join(root, cand.replace('/', os.sep))):
                        keep.append(cand)
                row[role] = '|'.join(keep)
            fixed += 1

    with open(INV, 'w', encoding='utf-8', newline='') as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter='\t')
        writer.writeheader()
        writer.writerows(rows)

    print('rows:', len(rows), 'cleared:', cleared, 'fixed_bundle:', fixed)
    print('backup:', backup)


if __name__ == '__main__':
    main()
