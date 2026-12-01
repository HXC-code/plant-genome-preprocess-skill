# -*- coding: utf-8 -*-
import csv, requests, json, urllib.parse, concurrent.futures

rows = list(csv.DictReader(open(r'D:\lab-task\07_REPORTS\problem_species_78_worklist_20261123.tsv', encoding='utf-8'), delimiter='\t'))
un = [r for r in rows if r['category'] == 'no_annotation']

def q(r):
    name = ' '.join(r['species'].split()[:2])
    u = 'https://genomevolution.org/coge/api/v1/genomes/search/%s' % urllib.parse.quote(name)
    try:
        d = requests.get(u, timeout=45).json()
        gs = []
        for g in d.get('genomes', []):
            gs.append({'id': g.get('id'), 'name': g.get('name'), 'info': g.get('info'),
                       'chromosome_count': g.get('chromosome_count'), 'deleted': g.get('deleted'),
                       'organism': (g.get('organism') or {}).get('name'), 'version': g.get('version')})
        return {'showid': r['showid'], 'species': r['species'], 'taxon': name, 'n': len(gs), 'genomes': gs}
    except Exception as e:
        return {'showid': r['showid'], 'species': r['species'], 'taxon': name, 'error': repr(e)[:150]}

with concurrent.futures.ThreadPoolExecutor(max_workers=6) as ex:
    res = list(ex.map(q, un))
json.dump(res, open(r'D:\lab-task\90_WORKBENCH\coge_scan.json', 'w', encoding='utf-8'), ensure_ascii=False, indent=1)
for x in res:
    gs = [g for g in x.get('genomes', []) if not g['deleted']]
    print('\n', x['showid'], x['species'], 'total', x.get('n'), 'live', len(gs))
    for g in gs[:6]:
        print('  ', g['id'], 'chr', g['chromosome_count'], g['info'][:110])
    if x.get('error'): print('ERR', x['error'])
