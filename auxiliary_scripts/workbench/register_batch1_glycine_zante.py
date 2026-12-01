# -*- coding: utf-8 -*-
import csv, os

base = r'D:\lab-task'
inv = os.path.join(base, '01_DATA_DOWNLOAD', 'resources', 'download_inventory.tsv')
val = os.path.join(base, '07_REPORTS', 'annotation_validity_corrected_20261123.tsv')
disp = os.path.join(base, '07_REPORTS', 'species_disposition_20261123.tsv')
work = os.path.join(base, '07_REPORTS', 'problem_species_78_worklist_20261123.tsv')

cases = {
 '2181': {
  'files': {'genome':'Glycine_cyrtoloba.genome.fasta','gff':'Glycine_cyrtoloba.simple5.gff','cds':'Glycine_cyrtoloba.cds.fa','pep':'Glycine_cyrtoloba.pep.fa'},
  'gff_type':'gene(55362)/mRNA(55362)/CDS(55362)', 'pair':'genome_gff:20/20', 'accession':'CAJQJG01',
  'status_before':'genome_only(no annotation)', 'action':'rescue',
  'reason':'LegumeInfo G1267.gnm1.ann1.HRFD 注释 + CAJQJG01 基因组；20 条 Chr 与 GFF 一一对应，四件套齐全',
  'evidence':'genome 1,279,815,267 bp/20 seqs; GFF 20/20 seqids; 55,362 genes/mRNAs/CDS; 54,991 ATG, 371 5-prime incomplete, 0 internal stop/0 frame',
  'note':'LegumeInfo G1267.gnm1.ann1.HRFD + CAJQJG01 genome; genome 1,279,815,267 bp/20 Chr; GFF 55,362 genes/mRNAs/CDS, 20/20 seqids; 54,991 ATG, 371 5-prime incomplete, 0 internal stop',
 },
 '2222': {
  'files': {'genome':'Glycine_syndetika.genome.fasta','gff':'Glycine_syndetika.simple5.gff','cds':'Glycine_syndetika.cds.fa','pep':'Glycine_syndetika.pep.fa'},
  'gff_type':'gene(54366)/mRNA(54366)/CDS(54366)', 'pair':'genome_gff:20/20', 'accession':'CAJQJU01',
  'status_before':'genome_only(no annotation)', 'action':'rescue',
  'reason':'LegumeInfo G1300.gnm1.ann1.RRK6 注释 + CAJQJU01 基因组；20 条 Chr 与 GFF 一一对应，四件套齐全',
  'evidence':'genome 942,908,937 bp/20 seqs; GFF 20/20 seqids; 54,366 genes/mRNAs/CDS; 54,072 ATG, 294 5-prime incomplete, 0 internal stop/0 frame',
  'note':'LegumeInfo G1300.gnm1.ann1.RRK6 + CAJQJU01 genome; genome 942,908,937 bp/20 Chr; GFF 54,366 genes/mRNAs/CDS, 20/20 seqids; 54,072 ATG, 294 5-prime incomplete, 0 internal stop',
 },
 '5905': {
  'files': {'genome':'Zantedeschia_elliottiana.genome.fasta','gff':'Zantedeschia_elliottiana.simple5.gff','cds':'Zantedeschia_elliottiana.cds.fa','pep':'Zantedeschia_elliottiana.pep.fa'},
  'gff_type':'gene(36165)/mRNA(36165)/CDS(36165)', 'pair':'genome_gff:108/108', 'accession':'JARZZO01',
  'status_before':'complete_suspect', 'action':'rescue',
  'reason':'ENA WGS JARZZO01 genome 与官方注释 108 个 seqid 全部匹配；官方 CDS/PEP 36,165 条，四件套齐全',
  'evidence':'genome 1,154,507,455 bp/308 seqs (Chr01-16 + Ctg); GFF 36,165 genes, 108/108 seqids present; official CDS/PEP 36,165 each',
  'note':'ENA WGS JARZZO01 genome + official manual annotation; genome 1,154,507,455 bp/308 seqs; GFF 36,165 genes, 108/108 seqids; official CDS/PEP 36,165 each',
 },
}

def update(path, sid, fn):
    rows = list(csv.DictReader(open(path, encoding='utf-8'), delimiter='\t'))
    fields = list(rows[0].keys())
    hit = 0
    for r in rows:
        if r.get('showid') == sid:
            fn(r); hit += 1
    if not hit:
        raise SystemExit('not found %s in %s' % (sid, path))
    with open(path, 'w', encoding='utf-8', newline='') as o:
        w = csv.DictWriter(o, fieldnames=fields, delimiter='\t')
        w.writeheader(); w.writerows(rows)
    return hit

def reg(sid, c):
    f = c['files']
    def f_inv(r):
        r['genome']=f['genome']; r['gff']=f['gff']; r['cds']=f['cds']; r['pep']=f['pep']
    def f_val(r):
        r['genome']=f['genome']; r['gff']=f['gff']; r['gff_type']=c['gff_type']
        r['cds']=f['cds']; r['pep']=f['pep']; r['pair']=c['pair']
        r['status']='complete'; r['action']=c['action']; r['category']='complete'; r['note']=c['note']
    def f_disp(r):
        r['status_before']=c['status_before']; r['gff_type']=c['gff_type']
        r['action']=c['action']; r['category']='complete'; r['reason']=c['reason']; r['evidence']=c['evidence']
        r['fix_genome']=f['genome']; r['fix_gff']=f['gff']; r['fix_cds']=f['cds']; r['fix_pep']=f['pep']
    def f_work(r):
        r['missing']=''; r['genome_file']=f['genome']; r['gff_file']=f['gff']
        r['cds_file']=f['cds']; r['pep_file']=f['pep']; r['accession']=c['accession']
    for p, fn in [(inv, f_inv), (val, f_val), (disp, f_disp), (work, f_work)]:
        n = update(p, sid, fn)
        print('updated', sid, os.path.basename(p), n, flush=True)

for sid, c in cases.items():
    reg(sid, c)
print('done')
