# -*- coding: utf-8 -*-
"""Register 193 (Ammopiptanthus nanus) as a WGDI-usable annotation-only species."""
import csv
import datetime
import os
import shutil

INV = r'D:\lab-task\01_DATA_DOWNLOAD\resources\download_inventory.tsv'
DISP = r'D:\lab-task\07_REPORTS\species_disposition_20261123.tsv'
CORR = r'D:\lab-task\07_REPORTS\annotation_validity_corrected_20261123.tsv'
BK = r'D:\lab-task\01_DATA_DOWNLOAD\resources\_backup'

GFF = 'EVM.final.gene.gff3'
CDS = 'EVM.final.gene.gff3.cds.fa'
PEP = 'EVM.final.gene.gff3.pep.fa'


def read(path):
    with open(path, encoding='utf-8-sig', newline='') as handle:
        return list(csv.DictReader(handle, delimiter='\t')), None


def write(path, rows, fields):
    with open(path, 'w', encoding='utf-8', newline='') as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter='\t', extrasaction='ignore')
        writer.writeheader()
        writer.writerows(rows)


def main():
    stamp = datetime.datetime.now().strftime('%Y%m%d_%H%M%S')
    os.makedirs(BK, exist_ok=True)
    shutil.copy2(INV, os.path.join(BK, f'download_inventory_{stamp}_before_193_register.tsv'))

    inv, fields = read(INV)
    fields = list(inv[0].keys())
    for row in inv:
        if row['showid'] == '193':
            row['gff'] = GFF
            row['cds'] = CDS
            row['pep'] = PEP
            print('inventory updated:', row['showid'], row['Species'], row['gff'], row['cds'], row['pep'])
            break
    write(INV, inv, fields)

    disp, fields = read(DISP)
    fields = list(disp[0].keys())
    for row in disp:
        if row['showid'] == '193':
            row['category'] = 'annotation_only'
            row['reason'] = 'GFF+CDS+PEP 三件套完整，缺 genome；管线允许省略 genome，WGDI 可用'
            row['evidence'] = 'GFF 37173 gene/mRNA, 633 seqids; CDS/PEP 37173 records'
            print('disposition updated:', row['showid'], row['category'])
            break
    write(DISP, disp, fields)

    corr, fields = read(CORR)
    fields = list(corr[0].keys())
    for row in corr:
        if row['showid'] == '193':
            row['status'] = 'annotation_only'
            row['action'] = 'keep'
            row['category'] = 'annotation_only'
            row['gff'] = GFF
            row['cds'] = CDS
            row['pep'] = PEP
            row['note'] = ('GFF+CDS+PEP 三件套完整，缺 genome；管线允许省略 genome，WGDI 可用; '
                           'GFF 37173 gene/mRNA, 633 seqids; CDS/PEP 37173 records')
            print('corrected updated:', row['showid'], row['status'])
            break
    write(CORR, corr, fields)


if __name__ == '__main__':
    main()
