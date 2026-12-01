# -*- coding: utf-8 -*-
"""Count gene/CDS/mRNA features inside GBFF files of genome-only species."""
import csv
import gzip
import os
import re

VALID = r'D:\lab-task\07_REPORTS\annotation_validity_20261123.tsv'
AUDIT = r'D:\lab-task\07_REPORTS\data_completeness_audit_20261123.tsv'
BASE = r'D:\lab-task\01_DATA_DOWNLOAD\data\downloads'
OUT = r'D:\lab-task\07_REPORTS\gbff_annotation_scan_20261123.tsv'

FEATURE_RE = re.compile(r'^\s{5}([A-Za-z_]+)\s')


def main():
    with open(VALID, encoding='utf-8-sig', newline='') as handle:
        valid = list(csv.DictReader(handle, delimiter='\t'))
    with open(AUDIT, encoding='utf-8-sig', newline='') as handle:
        audit = {r['showid']: r for r in csv.DictReader(handle, delimiter='\t')}

    rows = []
    for row in valid:
        if not row['status'].startswith('genome_only'):
            continue
        if (row.get('gff_type') or '').strip():
            continue
        d = audit.get(row['showid'], {}).get('dir', '')
        path = os.path.join(BASE, d)
        for name in os.listdir(path) if os.path.isdir(path) else []:
            if not name.lower().endswith(('.gbff.gz', '.gbff', '.gbk.gz', '.gbk')):
                continue
            full = os.path.join(path, name)
            counts = {'gene': 0, 'CDS': 0, 'mRNA': 0, 'tRNA': 0, 'rRNA': 0}
            opener = gzip.open if name.lower().endswith('.gz') else open
            with opener(full, 'rt', encoding='utf-8', errors='replace') as handle:
                for line in handle:
                    m = FEATURE_RE.match(line)
                    if m and m.group(1) in counts:
                        counts[m.group(1)] += 1
            rows.append({
                'showid': row['showid'], 'species_code': row['code'],
                'species': row['species'], 'file': name,
                'size_bytes': os.path.getsize(full),
                'genes': counts['gene'], 'CDS': counts['CDS'],
                'mRNA': counts['mRNA'], 'tRNA': counts['tRNA'], 'rRNA': counts['rRNA'],
                'dir': d,
            })
            print(row['showid'], row['species'], name, counts)

    with open(OUT, 'w', encoding='utf-8', newline='') as handle:
        fields = ['showid', 'species_code', 'species', 'file', 'size_bytes',
                  'genes', 'CDS', 'mRNA', 'tRNA', 'rRNA', 'dir']
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter='\t')
        writer.writeheader()
        writer.writerows(rows)
    print('written', OUT, len(rows))


if __name__ == '__main__':
    main()
