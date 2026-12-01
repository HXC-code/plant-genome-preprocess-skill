# -*- coding: utf-8 -*-
import csv, requests, json, os, concurrent.futures, urllib.parse, time

rows = list(csv.DictReader(open(r'D:\lab-task\07_REPORTS\problem_species_78_worklist_20261123.tsv', encoding='utf-8'), delimiter='\t'))
un = [r for r in rows if r['category'] != 'complete']

def q(r):
    name = ' '.join(r['species'].split()[:2])
    u = 'https://api.ncbi.nlm.nih.gov/datasets/v2alpha/genome/taxon/%s/dataset_report' % urllib.parse.quote(name)
    try:
        d = requests.get(u, params={'filters.has_annotation': 'true', 'page_size': 20}, timeout=45).json()
        reps = d.get('reports', [])
        out = []
        for rep in reps:
            ai = rep.get('annotation_info') or {}
            if not ai: continue
            out.append({'accession': rep.get('accession'), 'current': rep.get('current_accession'),
                        'name': rep.get('assembly_info', {}).get('assembly_name'),
                        'level': rep.get('assembly_info', {}).get('assembly_level'),
                        'annot': ai.get('name'), 'provider': ai.get('provider'),
                        'genes': (ai.get('stats') or {}).get('gene_counts', {}).get('total'),
                        'date': ai.get('release_date')})
        return {'showid': r['showid'], 'species': r['species'], 'taxon': name, 'reports': out}
    except Exception as e:
        return {'showid': r['showid'], 'species': r['species'], 'taxon': name, 'error': repr(e)[:120]}

with concurrent.futures.ThreadPoolExecutor(max_workers=8) as ex:
    res = list(ex.map(q, un))

json.dump(res, open(r'D:\lab-task\90_WORKBENCH\ncbi_annot_scan.json', 'w', encoding='utf-8'), ensure_ascii=False, indent=1)
for x in res:
    if x.get('reports'):
        print('\n', x['showid'], x['species'], 'HITS', len(x['reports']))
        for y in x['reports'][:5]: print('  ', y)
    elif x.get('error'):
        print('ERR', x['showid'], x['species'], x['error'])
print('\nwith_hits', sum(1 for x in res if x.get('reports')))
