# -*- coding: utf-8 -*-
import csv, os

root = r'D:\lab-task'
sid = '193'
files = {
    'genome': 'Ammopiptanthus_nanus.genome.fasta',
    'gff': 'Ammopiptanthus_nanus.simple5.gff',
    'cds': 'Ammopiptanthus_nanus.cds.fa',
    'pep': 'Ammopiptanthus_nanus.pep.fa',
}
note = ('GigaDB 100466 基因组与 EVM 注释存在 50/633 个 contig 对不上（约 11.3% mRNA 无法落位）；'
        '已保留 583 个可配对 contig、32,955 个 mRNA/CDS/PEP，可进 WGDI，但不是全量注释')
evidence = ('genome 718,439,174 bp/583 contigs; GFF 32,955 mRNAs, 583/633 seqids; '
            '32,955 CDS/PEP; 31,449 ATG, 1,506 non-ATG, 8 frame, 0 internal stop; '
            '原始 37,173 mRNAs 中 4,218 个位于缺失的 50 个 contig，未纳入')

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
    r['gff_type'] = 'mRNA(32955)/CDS(32955)'
    r['cds'] = files['cds']; r['pep'] = files['pep']
    r['pair'] = 'genome_gff:583/633'
    r['status'] = 'wgdi_ready_partial'; r['note'] = note; r['category'] = 'partial_wgdi'

def f_disp(r):
    r['gff_type'] = 'mRNA(32955)/CDS(32955)'
    r['action'] = 'partial_rescue'; r['category'] = 'partial_wgdi'
    r['reason'] = 'GigaDB 基因组与注释 50/633 contig 不匹配，只保留可配对部分，可进 WGDI'
    r['evidence'] = evidence
    r['fix_genome'] = files['genome']; r['fix_gff'] = files['gff']
    r['fix_cds'] = files['cds']; r['fix_pep'] = files['pep']

def f_work(r):
    r['missing'] = 'gff:583/633_seqids'
    r['genome_file'] = files['genome']; r['gff_file'] = files['gff']
    r['cds_file'] = files['cds']; r['pep_file'] = files['pep']
    r['category'] = 'partial_wgdi'

def f_inv(r):
    for k in files: r[k] = files[k]

update(os.path.join(root, '07_REPORTS', 'annotation_validity_corrected_20261123.tsv'), f_val)
update(os.path.join(root, '07_REPORTS', 'species_disposition_20261123.tsv'), f_disp)
update(os.path.join(root, '07_REPORTS', 'problem_species_78_worklist_20261123.tsv'), f_work)
update(os.path.join(root, '01_DATA_DOWNLOAD', 'resources', 'download_inventory.tsv'), f_inv)
print('done')
