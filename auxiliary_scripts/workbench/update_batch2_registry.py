# -*- coding: utf-8 -*-
"""Register batch2 solved species: 4, 485, 512."""
import csv, os

INV = r'D:\lab-task\01_DATA_DOWNLOAD\resources\download_inventory.tsv'
VAL = r'D:\lab-task\07_REPORTS\annotation_validity_corrected_20261123.tsv'
DISP = r'D:\lab-task\07_REPORTS\species_disposition_20261123.tsv'

inv_updates = {
    '4': {
        'gff': 'Abrus_cantoniensis.gff3',
        'genome': 'Abrus_cantoniensis.genome.fasta',
        'cds': 'Abrus_cantoniensis.cds.fa',
        'pep': 'Abrus_cantoniensis.pep.fa',
    },
    '485': {
        'gff': 'Aristolochia_contorta.simple5.gff',
        'genome': 'Aristolochia_contorta.genome.fasta',
        'cds': 'Aristolochia_contorta.cds.fa',
        'pep': 'Aristolochia_contorta.pep.fa',
    },
    '512': {
        'gff': 'Astragalus_alpinus.gff3.gz',
        'genome': 'Astragalus_alpinus.genome.fasta',
        'cds': 'Astragalus_alpinus.cds.fa',
        'pep': 'Astragalus_alpinus.pep.fa',
    },
}

val_updates = {
    '4': {
        'genome': 'Abrus_cantoniensis.genome.fasta',
        'gff': 'Abrus_cantoniensis.gff3',
        'gff_type': 'gene(25058)',
        'cds': 'Abrus_cantoniensis.cds.fa',
        'pep': 'Abrus_cantoniensis.pep.fa',
        'pair': 'genome_gff:24/24',
        'status': 'complete',
        'note': 'NCBI GCA_024086825.1 + Plant Genome Suppl GFF; genome 381,267,853 bp/29 seqs; GFF 25,058 genes/24 seqids all present; CDS/PEP 25,058, all ATG/no internal stop',
        'status_before': 'genome_only(no annotation)',
        'action': 'rescue',
        'category': 'complete',
    },
    '485': {
        'genome': 'Aristolochia_contorta.genome.fasta',
        'gff': 'Aristolochia_contorta.simple5.gff',
        'gff_type': 'simple5:18315',
        'cds': 'Aristolochia_contorta.cds.fa',
        'pep': 'Aristolochia_contorta.pep.fa',
        'pair': 'genome_gff:67/67',
        'status': 'complete_simple5',
        'note': 'PGDD Arico BED/CDS/PEP + NCBI GCA_022405105.1; genome 209,163,350 bp/67 seqids; GFF 18,315 transcripts all present; CDS/PEP 18,315, 18,297 ATG',
        'status_before': 'genome_only(no annotation)',
        'action': 'rescue',
        'category': 'complete_simple5',
    },
    '512': {
        'genome': 'Astragalus_alpinus.genome.fasta',
        'gff': 'Astragalus_alpinus.gff3.gz',
        'gff_type': 'gene(30567)/mRNA(48916)',
        'cds': 'Astragalus_alpinus.cds.fa',
        'pep': 'Astragalus_alpinus.pep.fa',
        'pair': 'genome_gff:90/90',
        'status': 'complete',
        'note': 'Ensembl AEGIS 2026_02 GCA_964188245.1; genome 766,579,426 bp/207 seqs; GFF 30,567 genes/48,916 mRNAs; CDS/PEP 48,916, 44,664 ATG, 4,252 partial 5, no internal stop',
        'status_before': 'genome_only(no annotation)',
        'action': 'rescue',
        'category': 'complete',
    },
}

disp_updates = {
    '4': {
        'action': 'rescue',
        'category': 'complete',
        'reason': '论文补充 GFF + NCBI genome；25,058 genes 四件套齐全',
        'evidence': 'genome 381,267,853 bp/29 seqs; GFF 24/24 seqids; CDS/PEP 25,058 all ATG',
        'fix_genome': 'Abrus_cantoniensis.genome.fasta',
        'fix_gff': 'Abrus_cantoniensis.gff3',
        'fix_cds': 'Abrus_cantoniensis.cds.fa',
        'fix_pep': 'Abrus_cantoniensis.pep.fa',
    },
    '485': {
        'action': 'rescue',
        'category': 'complete_simple5',
        'reason': 'PGDD Arico 注释 + NCBI GCA_022405105.1；18,315 transcripts 四件套齐全',
        'evidence': 'genome 209,163,350 bp/67 seqids; GFF 67/67; CDS/PEP 18,315',
        'fix_genome': 'Aristolochia_contorta.genome.fasta',
        'fix_gff': 'Aristolochia_contorta.simple5.gff',
        'fix_cds': 'Aristolochia_contorta.cds.fa',
        'fix_pep': 'Aristolochia_contorta.pep.fa',
    },
    '512': {
        'action': 'rescue',
        'category': 'complete',
        'reason': 'Ensembl AEGIS 注释 + genome；30,567 genes 四件套齐全',
        'evidence': 'genome 766,579,426 bp/207 seqs; 48,916 mRNAs; CDS/PEP 48,916',
        'fix_genome': 'Astragalus_alpinus.genome.fasta',
        'fix_gff': 'Astragalus_alpinus.gff3.gz',
        'fix_cds': 'Astragalus_alpinus.cds.fa',
        'fix_pep': 'Astragalus_alpinus.pep.fa',
    },
}


def update(path, updates):
    with open(path, encoding='utf-8', newline='') as fh:
        rows = list(csv.DictReader(fh, delimiter='\t'))
        fields = list(rows[0].keys()) if rows else []
    n = 0
    for row in rows:
        u = updates.get(row.get('showid'))
        if u:
            n += 1
            for k, v in u.items():
                if k in row:
                    row[k] = v
    with open(path, 'w', encoding='utf-8', newline='') as fh:
        w = csv.DictWriter(fh, fieldnames=fields, delimiter='\t', lineterminator='\n')
        w.writeheader()
        w.writerows(rows)
    print('updated', os.path.basename(path), 'matched', n, 'rows', len(rows))


update(INV, inv_updates)
update(VAL, val_updates)
update(DISP, disp_updates)
