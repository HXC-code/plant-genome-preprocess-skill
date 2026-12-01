# -*- coding: utf-8 -*-
"""Build the 78-problem-species worklist in batches of 8."""
import csv
import os
import re

DISP = r'D:\lab-task\07_REPORTS\species_disposition_20261123.tsv'
AUDIT = r'D:\lab-task\07_REPORTS\data_completeness_audit_20261123.tsv'
OUT = r'D:\lab-task\07_REPORTS\problem_species_78_worklist_20261123.tsv'
BASE = r'D:\lab-task\01_DATA_DOWNLOAD\data\downloads'
ARCH = r'D:\lab-task\99_ARCHIVE\excluded_species_20261123'

CAT_ORDER = {
    'annotation_only_simple5': 1,
    'annotation_only': 1,
    'inaccurate_pairing': 1,
    'no_annotation': 2,
    'placeholder_no_data': 3,
}


def read_tsv(path):
    with open(path, encoding='utf-8-sig', newline='') as handle:
        return list(csv.DictReader(handle, delimiter='\t'))


def accession(name):
    if not name:
        return ''
    m = re.search(r'(GC[AF]_\d+\.\d+)', name, re.I)
    if m:
        return m.group(1)
    m = re.search(r'(GWH[A-Za-z]{2,}\d+)', name)
    if m:
        return m.group(1)
    return ''


def main():
    disp = read_tsv(DISP)
    audit = {r['showid']: r for r in read_tsv(AUDIT)}
    rows = []
    for d in disp:
        cat = d['category']
        if cat not in CAT_ORDER:
            continue
        a = audit.get(d['showid'], {})
        if d['action'] == 'quarantine':
            sub = 'no_annotation' if cat == 'no_annotation' else 'inaccurate_pairing'
            root = os.path.join(ARCH, sub, d['dir'])
        else:
            root = os.path.join(BASE, d['dir'])
        if cat == 'annotation_only_simple5':
            missing = 'genome'
        elif cat == 'annotation_only':
            missing = 'genome'
        elif cat == 'inaccurate_pairing':
            missing = 'matching genome / annotation'
        elif cat == 'no_annotation':
            missing = 'gff+cds+pep'
        else:
            missing = 'genome+gff+cds+pep'
        genome_file = a.get('genome_file', '') or ''
        gff_file = a.get('gff_file', '') or ''
        cds_file = a.get('cds_file', '') or ''
        pep_file = a.get('pep_file', '') or ''
        rows.append({
            'showid': d['showid'], 'species_code': d['species_code'],
            'species': d['species'], 'category': cat, 'missing': missing,
            'genome_file': genome_file, 'gff_file': gff_file,
            'cds_file': cds_file, 'pep_file': pep_file,
            'accession': accession(genome_file),
            'dir': d['dir'], 'root': root,
            'priority': CAT_ORDER[cat],
        })
    rows.sort(key=lambda r: (r['priority'], int(r['showid'])))
    for i, r in enumerate(rows):
        r['batch'] = i // 8 + 1
        r['batch_pos'] = i % 8 + 1
    with open(OUT, 'w', encoding='utf-8', newline='') as handle:
        fields = ['batch', 'batch_pos', 'showid', 'species_code', 'species',
                  'category', 'missing', 'genome_file', 'gff_file', 'cds_file',
                  'pep_file', 'accession', 'dir', 'root']
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter='\t',
                                extrasaction='ignore')
        writer.writeheader()
        writer.writerows(rows)
    print('total', len(rows), 'batches', (len(rows) + 7) // 8)
    for b in range(1, (len(rows) + 7) // 8 + 1):
        ids = [r['showid'] for r in rows if r['batch'] == b]
        print('batch', b, len(ids), ','.join(ids))
    print('written', OUT)


if __name__ == '__main__':
    main()
