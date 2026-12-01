# -*- coding: utf-8 -*-
"""Update registry after batch1 rescues (4289, 4309 complete; 5905 annotation_only)."""
import csv
import os

INV = r'D:\lab-task\01_DATA_DOWNLOAD\resources\download_inventory.tsv'
VAL = r'D:\lab-task\07_REPORTS\annotation_validity_corrected_20261123.tsv'
DISP = r'D:\lab-task\07_REPORTS\species_disposition_20261123.tsv'

inv_updates = {
    '612': {'genome': 'B_purpurea.genome.fasta'},
    '4289': {'genome': 'Pinellia_pedatisecta.genome.fasta'},
    '4309': {'genome': 'Pstratiotes_genome.fasta'},
    '5905': {
        'genome': '',
        'gff': r'manual_annotation/5905_Zantedeschia_elliottiana.gff3.gz',
        'cds': r'manual_annotation/5905_Zantedeschia_elliottiana.cds.fa.gz',
        'pep': r'manual_annotation/5905_Zantedeschia_elliottiana.pep.fa.gz',
    },
}

val_updates = {
    '612': {
        'genome': 'B_purpurea.genome.fasta',
        'gff_type': 'gene(29534)',
        'pair': 'genome_gff:1355/1355',
        'status': 'complete',
        'note': 'CNGB CNP0001583/CNA0019275; genome 285,147,376 bp/7,059 scaffolds; GFF 1,355 seqids all present; CDS/PEP 29,534',
        'status_before': 'annotation_only',
        'action': 'rescue',
        'category': 'complete',
    },
    '4289': {
        'genome': 'Pinellia_pedatisecta.genome.fasta',
        'gff': 'Pinellia_pedatisecta.gff.gz',
        'gff_type': 'simple5:24639',
        'pair': 'genome_gff:654/654',
        'status': 'complete_simple5',
        'note': 'CNGB CNP0003127/CNA0050702; genome 1,182,534,442 bp; GFF 24,639 transcripts/654 seqids all present; CDS/PEP 24,639',
        'status_before': 'annotation_only_simple5',
        'action': 'rescue',
        'category': 'complete_simple5',
    },
    '4309': {
        'genome': 'Pstratiotes_genome.fasta',
        'gff': 'Pistia_stratiotes.gff.gz',
        'gff_type': 'simple5:20356',
        'pair': 'genome_gff:78/78',
        'status': 'complete_simple5',
        'note': 'CNGB CNP0002271/CNA0036302; genome 312,141,237 bp; GFF 20,356 transcripts/78 seqids all present; CDS/PEP 20,356',
        'status_before': 'annotation_only_simple5',
        'action': 'rescue',
        'category': 'complete_simple5',
    },
    '5905': {
        'genome': '',
        'gff': r'manual_annotation/5905_Zantedeschia_elliottiana.gff3.gz',
        'gff_type': 'gene(36165)',
        'cds': r'manual_annotation/5905_Zantedeschia_elliottiana.cds.fa.gz',
        'pep': r'manual_annotation/5905_Zantedeschia_elliottiana.pep.fa.gz',
        'pair': '',
        'status': 'annotation_only',
        'note': '注释三件套 36,165 gene/mRNA/CDS/PEP 完全对齐，108 seqids; 旧 genome GCA_030544215.1 与注释 0% 重叠，已剔除；genome 仍在找 Figshare 22656112',
        'status_before': 'excluded_inaccurate_pairing',
        'action': 'restore_annotation_only',
        'category': 'annotation_only',
    },
}

disp_updates = {
    '612': {
        'action': 'rescue',
        'category': 'complete',
        'reason': 'CNGB CNA0019275 四件套齐全；genome 285,147,376 bp，1,355 个 GFF seqid 全命中',
    },
    '4289': {
        'action': 'rescue',
        'category': 'complete_simple5',
        'reason': 'CNGB CNA0050702 四件套齐全；genome 1,182,534,442 bp，654 个 GFF seqid 全命中',
    },
    '4309': {
        'action': 'rescue',
        'category': 'complete_simple5',
        'reason': 'CNGB CNA0036302 四件套齐全；genome 312,141,237 bp，78 个 GFF seqid 全命中',
    },
    '5905': {
        'action': 'restore_annotation_only',
        'category': 'annotation_only',
        'reason': 'manual_annotation 的 GFF/CDS/PEP 36,165 条完全对齐；配错的 GCA genome 剔除，保留注释进 WGDI',
        'evidence': '36165 gene/mRNA/CDS/PEP; 108 seqids; 旧 genome 0% overlap',
        'fix_genome': '',
    },
}


def update(path, updates):
    with open(path, encoding='utf-8', newline='') as fh:
        rows = list(csv.DictReader(fh, delimiter='\t'))
        fields = rows[0].keys() if rows else []
    for row in rows:
        u = updates.get(row.get('showid'))
        if u:
            for k, v in u.items():
                if k in row:
                    row[k] = v
    with open(path, 'w', encoding='utf-8', newline='') as fh:
        w = csv.DictWriter(fh, fieldnames=list(fields), delimiter='\t', lineterminator='\n')
        w.writeheader()
        w.writerows(rows)
    print('updated', path, 'rows', len(rows))


update(INV, inv_updates)
update(VAL, val_updates)
update(DISP, disp_updates)
