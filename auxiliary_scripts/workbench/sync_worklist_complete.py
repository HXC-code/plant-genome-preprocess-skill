# -*- coding: utf-8 -*-
import csv, os

root = r'D:\lab-task'
vpath = os.path.join(root, '07_REPORTS', 'annotation_validity_corrected_20261123.tsv')
wpath = os.path.join(root, '07_REPORTS', 'problem_species_78_worklist_20261123.tsv')
ipath = os.path.join(root, '01_DATA_DOWNLOAD', 'resources', 'download_inventory.tsv')

val = {r['showid']: r for r in csv.DictReader(open(vpath, encoding='utf-8'), delimiter='\t')}
inv = {r['showid']: r for r in csv.DictReader(open(ipath, encoding='utf-8'), delimiter='\t')}
rows = list(csv.DictReader(open(wpath, encoding='utf-8'), delimiter='\t'))
fields = list(rows[0].keys())

n = 0
for r in rows:
    v = val.get(r['showid'])
    if not v: continue
    if v['status'] not in ('complete', 'complete_simple5'):
        continue
    d = os.path.join(root, '01_DATA_DOWNLOAD', 'data', 'downloads', r.get('dir', ''))
    # dir may be absent; locate via validity dir
    d = os.path.join(root, '01_DATA_DOWNLOAD', 'data', 'downloads', v.get('dir', ''))
    for key, vkey in [('genome_file','genome'), ('gff_file','gff'), ('cds_file','cds'), ('pep_file','pep')]:
        r[key] = v.get(vkey, '')
    r['missing'] = ''
    r['category'] = 'complete'
    if r['showid'] in inv and inv[r['showid']].get('accession'):
        r['accession'] = inv[r['showid']]['accession']
    n += 1
    print('sync', r['showid'], r['species'], r['genome_file'], r['gff_file'], flush=True)

with open(wpath, 'w', encoding='utf-8', newline='') as o:
    w = csv.DictWriter(o, fieldnames=fields, delimiter='\t')
    w.writeheader(); w.writerows(rows)
print('synced', n)
