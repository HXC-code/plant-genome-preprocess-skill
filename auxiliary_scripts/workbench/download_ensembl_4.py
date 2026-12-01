# -*- coding: utf-8 -*-
import json, os, requests, time, sys

base = r'D:\lab-task'
manifest = json.load(open(r'D:\lab-task\90_WORKBENCH\ensembl_species.json', encoding='utf-8'))['species']
items = {
 '2578': 'Inga_oerstediana',
 '2986': 'Medicago_arabica',
 '5617': 'Trifolium_occidentale',
 '2989': 'Medicago_lupulina',
}
# target dirs
dirs = {}
for sid in items:
    hits = [d for d in os.listdir(os.path.join(base,'01_DATA_DOWNLOAD','data','downloads')) if d.startswith(sid+'_')]
    dirs[sid] = os.path.join(base,'01_DATA_DOWNLOAD','data','downloads',hits[0])
print(dirs, flush=True)

def get_paths(key):
    rec = manifest[key]
    gca, asm = next(iter(rec['assemblies'].items()))
    prov = asm['genebuild_providers']['ensembl']
    rel = next(iter(prov))
    files = prov[rel]['paths']['genebuild']['files']['annotations']
    gff = files['genes.gff3.gz']
    pep = files['pep.fa.bgz']
    genome = asm['assembly']['files']['genome_sequences']['unmasked.fa.bgz']
    return gca, gff, pep, genome

def dl(rel, out):
    if os.path.exists(out) and os.path.getsize(out) > 10000:
        return out, os.path.getsize(out)
    url = 'https://ftp.ebi.ac.uk/pub/ensemblorganisms/' + rel
    for attempt in range(5):
        try:
            with requests.get(url, stream=True, timeout=(30,180)) as r:
                print('GET', os.path.basename(out), r.status_code, r.headers.get('content-length'), flush=True)
                if r.status_code != 200: raise RuntimeError('status %s' % r.status_code)
                tmp = out + '.tmp'
                with open(tmp, 'wb') as f:
                    for b in r.iter_content(1024*1024):
                        if b: f.write(b)
                os.replace(tmp, out)
                return out, os.path.getsize(out)
        except Exception as e:
            print('retry', os.path.basename(out), attempt, repr(e)[:100], flush=True)
            time.sleep(4)
    raise RuntimeError('failed ' + out)

for sid,key in items.items():
    gca,gff,pep,genome = get_paths(key)
    d = dirs[sid]
    print('\n###',sid,key,gca,gff,pep,genome, flush=True)
    print(dl(gff, os.path.join(d,'ensembl_genes.gff3.gz')), flush=True)
    print(dl(pep, os.path.join(d,'ensembl_pep.fa.bgz')), flush=True)
    if True:
        print(dl(genome, os.path.join(d,'ensembl_unmasked.fa.bgz')), flush=True)
print('DONE')
