# -*- coding: utf-8 -*-
import csv, os, shutil

base = r'D:\lab-task'
inv = os.path.join(base, '01_DATA_DOWNLOAD', 'resources', 'download_inventory.tsv')
val = os.path.join(base, '07_REPORTS', 'annotation_validity_corrected_20261123.tsv')
disp = os.path.join(base, '07_REPORTS', 'species_disposition_20261123.tsv')
work = os.path.join(base, '07_REPORTS', 'problem_species_78_worklist_20261123.tsv')

files = {
    'genome': 'Ceratonia_siliqua.genome.fasta',
    'gff': 'Ceratonia_siliqua.simple5.gff',
    'cds': 'Ceratonia_siliqua.cds.fa',
    'pep': 'Ceratonia_siliqua.pep.fa',
}

def update(path, fn):
    rows = list(csv.DictReader(open(path, encoding='utf-8'), delimiter='\t'))
    fields = rows[0].keys()
    for r in rows:
        if r.get('showid') == '1121':
            fn(r)
    with open(path, 'w', encoding='utf-8', newline='') as o:
        w = csv.DictWriter(o, fieldnames=list(fields), delimiter='\t')
        w.writeheader(); w.writerows(rows)

def f_inv(r):
    r['genome'] = files['genome']; r['gff'] = files['gff']
    r['cds'] = files['cds']; r['pep'] = files['pep']

def f_val(r):
    r['genome'] = files['genome']; r['gff'] = files['gff']
    r['gff_type'] = 'gene(26547)/mRNA(30295)'
    r['cds'] = files['cds']; r['pep'] = files['pep']
    r['pair'] = 'genome_gff:25/25'
    r['status'] = 'complete'; r['action'] = 'rescue'; r['category'] = 'complete'
    r['note'] = ('GCA_055554145.1 (PRJNA927143; 501 Mb chromosome-scale) + GitLab carob Liftoff GFF; '
                 'genome 492,539,859 bp/73 seqs (12 chr + 61 unplaced); GFF 25/25 seqids present; '
                 '26,547 genes/30,295 mRNAs; CDS/PEP 30,295, all ATG/no internal stop')

def f_disp(r):
    r['status_before'] = 'genome_only(no annotation)'
    r['gff_type'] = 'gene(26547)/mRNA(30295)'
    r['action'] = 'rescue'; r['category'] = 'complete'
    r['reason'] = 'GCA_055554145.1 染色体级 genome + GitLab Liftoff GFF；30,295 转录本四件套齐全'
    r['evidence'] = 'genome 492,539,859 bp/73 seqs; scaffold_1..12 长度与 GFF 对齐; 30,295 CDS 全部 ATG/no internal stop'
    r['fix_genome'] = files['genome']; r['fix_gff'] = files['gff']
    r['fix_cds'] = files['cds']; r['fix_pep'] = files['pep']

def f_work(r):
    r['missing'] = ''
    r['genome_file'] = files['genome']; r['gff_file'] = files['gff']
    r['cds_file'] = files['cds']; r['pep_file'] = files['pep']
    r['accession'] = 'GCA_055554145.1'

for p, fn in [(inv, f_inv), (val, f_val), (disp, f_disp), (work, f_work)]:
    update(p, fn)
    print('updated', p)
print('done')
