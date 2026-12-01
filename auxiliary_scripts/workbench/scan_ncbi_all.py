# -*- coding: utf-8 -*-
import csv, requests, json, urllib.parse, concurrent.futures

rows = list(csv.DictReader(open(r'D:\lab-task\07_REPORTS\problem_species_78_worklist_20261123.tsv', encoding='utf-8'), delimiter='\t'))
un = [r for r in rows if r['category'] == 'placeholder_no_data']

def q(r):
    name = ' '.join(r['species'].split()[:2])
    u = 'https://api.ncbi.nlm.nih.gov/datasets/v2alpha/genome/taxon/%s/dataset_report' % urllib.parse.quote(name)
    try:
        d = requests.get(u, params={'page_size': 30}, timeout=45).json()
        out = []
        for rep in d.get('reports', []):
            ai = rep.get('annotation_info') or {}
            out.append({'accession': rep.get('accession'), 'current': rep.get('current_accession'),
                        'name': rep.get('assembly_info', {}).get('assembly_name'),
                        'level': rep.get('assembly_info', {}).get('assembly_level'),
                        'date': rep.get('assembly_info', {}).get('release_date'),
                        'annot': bool(ai), 'provider': ai.get('provider'),
                        'genes': (ai.get('stats') or {}).get('gene_counts', {}).get('total')})
        return {'showid': r['showid'], 'species': r['species'], 'taxon': name, 'n': len(out), 'reports': out}
    except Exception as e:
        return {'showid': r['showid'], 'species': r['species'], 'taxon': name, 'error': repr(e)[:120]}

with concurrent.futures.ThreadPoolExecutor(max_workers=8) as ex:
    res = list(ex.map(q, un))
json.dump(res, open(r'D:\lab-task\90_WORKBENCH\ncbi_all_scan.json', 'w', encoding='utf-8'), ensure_ascii=False, indent=1)
for x in res:
    if x.get('reports'):
        print('\n', x['showid'], x['species'], 'N', x['n'])
        for y in x['reports'][:3]: print('  ', y)
    elif x.get('error'):
        print('ERR', x['showid'], x['species'], x['error'])
print('\nwith_genome', sum(1 for x in res if x.get('reports')))
