# -*- coding: utf-8 -*-
import csv, os

root = r'D:\lab-task'
sid = '1629'
files = {
    'genome': 'Dalbergia_odorifera.genome.fasta',
    'gff': 'Dalbergia_odorifera.simple5.gff',
    'cds': 'Dalbergia_odorifera.cds.fa',
    'pep': 'Dalbergia_odorifera.pep.fa',
}
note = ('GigaDB 100760 genome 384 条序列（10 条 chr + 374 scaffold，638.3 Mb）；'
        'GFF simple5 175/175 seqid 全部命中，30,092 个 gene models；官方 CDS/PEP 各 30,092 条')
evidence = ('genome 638,276,160 bp/384 seqs; GFF 30,092 gene models, 175/175 seqids; '
            'CDS/PEP 30,092 each; 29,814 ATG, 278 non-ATG, 192 frame, 107 internal stop（官方 CDS 原样保留）')

def update(path, fn):
    rows = list(csv.DictReader(open(path, encoding='utf-8'), delimiter='\t'))
    fields = list(rows[0].keys())
    hit = 0
    for r in rows:
        if r.get('showid') == sid:
            fn(r); hit += 1
    if not hit: raise SystemExit('not found ' + path)
    with open(path, 'w', encoding='utf-8', newline='') as o:
        w = csv.DictWriter(o, fieldnames=fields, delimiter='\t')
        w.writeheader(); w.writerows(rows)
    print('updated', os.path.basename(path), hit)

def f_val(r):
    r['genome'] = files['genome']; r['gff'] = files['gff']
    r['gff_type'] = 'simple5:30092'
    r['cds'] = files['cds']; r['pep'] = files['pep']
    r['pair'] = 'genome_gff:175/175'
    r['status'] = 'complete'; r['note'] = note; r['category'] = 'complete'

def f_disp(r):
    r['gff_type'] = 'simple5:30092'
    r['action'] = 'rescue'; r['category'] = 'complete'
    r['reason'] = 'GigaDB 100760 genome+simple5 注释全量配对，四件套齐全'
    r['evidence'] = evidence
    r['fix_genome'] = files['genome']; r['fix_gff'] = files['gff']
    r['fix_cds'] = files['cds']; r['fix_pep'] = files['pep']

def f_work(r):
    r['missing'] = ''
    r['genome_file'] = files['genome']; r['gff_file'] = files['gff']
    r['cds_file'] = files['cds']; r['pep_file'] = files['pep']
    r['category'] = 'complete'

def f_inv(r):
    for k in files: r[k] = files[k]

update(os.path.join(root, '07_REPORTS', 'annotation_validity_corrected_20261123.tsv'), f_val)
update(os.path.join(root, '07_REPORTS', 'species_disposition_20261123.tsv'), f_disp)
update(os.path.join(root, '07_REPORTS', 'problem_species_78_worklist_20261123.tsv'), f_work)
update(os.path.join(root, '01_DATA_DOWNLOAD', 'resources', 'download_inventory.tsv'), f_inv)
print('done')
