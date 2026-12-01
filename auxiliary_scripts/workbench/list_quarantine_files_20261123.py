# -*- coding: utf-8 -*-
"""List every quarantined file for recoverability."""
import csv
import os

DISP = r'D:\lab-task\07_REPORTS\species_disposition_20261123.tsv'
ARCH = r'D:\lab-task\99_ARCHIVE\excluded_species_20261123'
BASE = r'D:\lab-task\01_DATA_DOWNLOAD\data\downloads'
OUT = r'D:\lab-task\07_REPORTS\quarantine_species_files_20261123.tsv'


def main():
    with open(DISP, encoding='utf-8-sig', newline='') as handle:
        disp = [r for r in csv.DictReader(handle, delimiter='\t') if r['action'] == 'quarantine']
    rows = []
    for d in disp:
        category = d['category']
        target_root = os.path.join(ARCH, category, d['dir'])
        for cur, _dirs, files in os.walk(target_root):
            for name in files:
                full = os.path.join(cur, name)
                rel = os.path.relpath(full, target_root)
                rows.append({
                    'showid': d['showid'], 'species_code': d['species_code'],
                    'species': d['species'], 'category': category,
                    'relative_path': rel,
                    'size_bytes': os.path.getsize(full),
                    'original_path': os.path.join(BASE, d['dir'], rel),
                    'archived_path': full,
                })
    with open(OUT, 'w', encoding='utf-8', newline='') as handle:
        fields = ['showid', 'species_code', 'species', 'category', 'relative_path',
                  'size_bytes', 'original_path', 'archived_path']
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter='\t')
        writer.writeheader()
        writer.writerows(rows)
    print('files:', len(rows), 'bytes:', sum(r['size_bytes'] for r in rows))
    print('written', OUT)


if __name__ == '__main__':
    main()
