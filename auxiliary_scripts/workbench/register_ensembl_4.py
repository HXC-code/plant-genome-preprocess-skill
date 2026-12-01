# -*- coding: utf-8 -*-
import csv, json, os

ROOT = r'D:\lab-task'
VAL = json.load(open(os.path.join(ROOT,'90_WORKBENCH','ensembl_4_validation.json'), encoding='utf-8'))
STATS = json.load(open(os.path.join(ROOT,'90_WORKBENCH','ensembl_4_stats.json'), encoding='utf-8'))

REC = {
 '2578': dict(sp='Inga_oerstediana', gca='GCA_963210345.1', asm='drIngOers1.1', rel='2024_04',
              old='genome_only(no annotation)', pep_note='官方 PEP 52,164/52,164 全匹配'),
 '2986': dict(sp='Medicago_arabica', gca='GCA_946800305.1', asm='drMedArab1.1', rel='2024_02',
              old='genome_only(no annotation)', pep_note='官方 PEP 32,674/32,674 全匹配'),
 '5617': dict(sp='Trifolium_occidentale', gca='GCA_964059555.1', asm='drTriOcci1.hap1.1', rel='2025_01',
              old='genome_only(no annotation)', pep_note='Ensembl 官方 PEP 仅 21,217 条（canonical），其余 12,838 条由 GFF CDS 翻译补齐，12 条官方 PEP 与 CDS 不一致'),
 '2989': dict(sp='Medicago_lupulina', gca='GCA_958299785.1', asm='drMedLupu1.1', rel='2024_02',
              old='no_data', pep_note='官方 PEP 36,014/36,014，36,013 条与 CDS 翻译一致'),
}

def read_tsv(p):
    with open(p, encoding='utf-8', newline='') as f:
        rd = csv.DictReader(f, delimiter='\t')
        rows = list(rd)
        return rows, rd.fieldnames

def write_tsv(p, rows, fields):
    with open(p, 'w', encoding='utf-8', newline='') as f:
        w = csv.DictWriter(f, fieldnames=fields, delimiter='\t', lineterminator='\n')
        w.writeheader(); w.writerows(rows)

def evidence(sid, r):
    v = VAL[sid]; st = STATS.get(sid, {})
    n = v['seqids_simple5']
    s = ('Ensembl %s（%s，release %s）；genome %s bp/%d seqs；simple5 %d transcripts/%d genes，%d/%d seqids 命中；'
         'CDS/PEP %d；%d ATG、%d non-ATG、%d frame、%d internal stop；%s') % (
         r['gca'], r['asm'], r['rel'], format(v['genome_bp'], ','), v['genome_seqs'],
         v['simple5'], v['gene_models'], n, n, v['cds'],
         v['startM'], v['startNonM'], v['frame_not3'], v['internal_stop'], r['pep_note'])
    return s

# inventory
inv, invf = read_tsv(os.path.join(ROOT,'01_DATA_DOWNLOAD','resources','download_inventory.tsv'))
for row in inv:
    sid = row['showid']
    if sid in REC:
        r = REC[sid]; sp = r['sp']
        row.update(gff=sp+'.simple5.gff', genome=sp+'.genome.fasta', cds=sp+'.cds.fa', pep=sp+'.pep.fa')
write_tsv(os.path.join(ROOT,'01_DATA_DOWNLOAD','resources','download_inventory.tsv'), inv, invf)

# validity
val, valf = read_tsv(os.path.join(ROOT,'07_REPORTS','annotation_validity_corrected_20261123.tsv'))
for row in val:
    sid = row['showid']
    if sid in REC:
        r = REC[sid]; v = VAL[sid]; sp = r['sp']; n = v['seqids_simple5']
        row.update(genome=sp+'.genome.fasta', gff=sp+'.simple5.gff', gff_type='simple5:%d' % v['simple5'],
                   cds=sp+'.cds.fa', pep=sp+'.pep.fa', pair='genome_gff:%d/%d' % (n,n),
                   status='complete', note=evidence(sid,r), status_before=r['old'],
                   action='rescue', category='complete')
write_tsv(os.path.join(ROOT,'07_REPORTS','annotation_validity_corrected_20261123.tsv'), val, valf)

# worklist
work, workf = read_tsv(os.path.join(ROOT,'07_REPORTS','problem_species_78_worklist_20261123.tsv'))
for row in work:
    sid = row['showid']
    if sid in REC:
        r = REC[sid]; sp = r['sp']
        d = os.path.join(ROOT,'01_DATA_DOWNLOAD','data','downloads',sid+'_Fabales_Fabaceae('+sp.replace('_',' ')+')')
        row.update(category='complete', missing='', genome_file=sp+'.genome.fasta',
                   gff_file=sp+'.simple5.gff', cds_file=sp+'.cds.fa', pep_file=sp+'.pep.fa',
                   accession=r['gca'], dir=os.path.basename(d), root=d)
write_tsv(os.path.join(ROOT,'07_REPORTS','problem_species_78_worklist_20261123.tsv'), work, workf)

# disposition
disp, dispf = read_tsv(os.path.join(ROOT,'07_REPORTS','species_disposition_20261123.tsv'))
for row in disp:
    sid = row['showid']
    if sid in REC:
        r = REC[sid]; v = VAL[sid]; sp = r['sp']
        row.update(status_before=r['old'], gff_type='simple5:%d' % v['simple5'], action='rescue', category='complete',
                   reason='Ensembl 按 GCA 分目录提供 GFF3/PEP/unmasked genome；四件套已生成并体检',
                   evidence=evidence(sid,r), fix_genome=sp+'.genome.fasta', fix_gff=sp+'.simple5.gff',
                   fix_cds=sp+'.cds.fa', fix_pep=sp+'.pep.fa')
write_tsv(os.path.join(ROOT,'07_REPORTS','species_disposition_20261123.tsv'), disp, dispf)
print('registered 4 species into inventory/validity/worklist/disposition')

# add 2578 to stats file using validation values for completeness
if '2578' not in STATS:
    v = VAL['2578']
    STATS['2578'] = {'species': v['species'], 'sid':'2578', 'genome_seqs':v['genome_seqs'], 'genome_bp':v['genome_bp'],
                     'genes_total':v['gene_models'], 'protein_coding':v['simple5'], 'written':v['simple5'],
                     'seqids_in_simple5':v['seqids_simple5'], 'cds_exact_match_pep':v['exact'],
                     'cds_mismatch_pep':v['mismatch'], 'no_pep':0,
                     'start_ATG':v['startM'], 'start_nonATG':v['startNonM'],
                     'frame_not_multiple3':v['frame_not3'], 'internal_stop':v['internal_stop'], 'sizes':{}}
    json.dump(STATS, open(os.path.join(ROOT,'90_WORKBENCH','ensembl_4_stats.json'),'w',encoding='utf-8'), ensure_ascii=False, indent=1)
print('stats entries:', sorted(STATS))
