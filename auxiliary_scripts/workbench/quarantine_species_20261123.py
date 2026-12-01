# -*- coding: utf-8 -*-
"""Quarantine species with no annotation / inaccurate cross-source pairing.

Move whole species directories (not delete) into 99_ARCHIVE, write a
per-species manifest, and produce a full 207-species disposition table.
"""
import csv
import os
import shutil
import sys
import datetime

BASE = r'D:\lab-task\01_DATA_DOWNLOAD\data\downloads'
VALID = r'D:\lab-task\07_REPORTS\annotation_validity_20261123.tsv'
AUDIT = r'D:\lab-task\07_REPORTS\data_completeness_audit_20261123.tsv'
ARCH = r'D:\lab-task\99_ARCHIVE\excluded_species_20261123'
DISP = r'D:\lab-task\07_REPORTS\species_disposition_20261123.tsv'
MANI = r'D:\lab-task\07_REPORTS\quarantine_species_manifest_20261123.tsv'

# Cross-source species whose annotation and genome have zero seqid overlap.
INACCURATE = {
    '5905': 'top genome vs manual GFF: 0/308 shared (GFF 108 seqids); manual genome 0/3000; no matching assembly',
}

# Same-directory complete quartets recovered by bundle check (all 100% seqid overlap).
FIX_BUNDLE = {
    '137': {
        'genome': r'figshare_download\Albizia_julibrissin_scaffolds_v1.fa.gz',
        'gff': r'figshare_download\Albizia_julibrissin_scaffolds_v1_genes.gff.gz',
        'cds': r'figshare_download\Albizia_julibrissin_scaffold.cds.gz',
        'pep': r'figshare_download\Albizia_julibrissin_scaffold.pep.gz',
    },
    '1238': {
        'genome': r'alt_assembly\Cbijugum.genome.fa.gz',
        'gff': r'alt_assembly\Cbijugum.gff.gz',
        'cds': r'alt_assembly\Cbijugum.cds.fa.gz',
        'pep': r'alt_assembly\Cbijugum.pep.fa.gz',
    },
    '1240': {
        'genome': r'alt_assembly\Ccuneatum.genome.fa.gz',
        'gff': r'alt_assembly\Ccuneatum.gff.gz',
        'cds': r'alt_assembly\Ccuneatum.cds.fa.gz',
        'pep': r'alt_assembly\Ccuneatum.pep.fa.gz',
    },
    '1242': {
        'genome': r'alt_assembly\Cjudaicum.genome.fa.gz',
        'gff': r'alt_assembly\Cjudaicum.gff.gz',
        'cds': r'alt_assembly\Cjudaicum.cds.fa.gz',
        'pep': r'alt_assembly\Cjudaicum.pep.fa.gz',
    },
    '1243': {
        'genome': r'alt_assembly\Cpinnatifidum.genome.fa.gz',
        'gff': r'alt_assembly\Cpinnatifidum.gff.gz',
        'cds': r'alt_assembly\Cpinnatifidum.cds.fa.gz',
        'pep': r'alt_assembly\Cpinnatifidum.pep.fa.gz',
    },
    '1658': {
        'genome': r'figshare_download\Delonix_regia_scaffolds_v1.fa.gz',
        'gff': r'figshare_download\Delonix_regia_scaffolds_v1_genes.gff.gz',
        'cds': r'figshare_download\Delonix_regia_scaffold.cds.gz',
        'pep': r'figshare_download\Delonix_regia_scaffold.pep.gz',
    },
    '2179': {
        'genome': r'figshare_download\Gleditsia_sinensis_scaffolds_v1.fa.gz',
        'gff': r'figshare_download\Gleditsia_sinensis_scaffolds_v1_genes.gff.gz',
        'cds': r'figshare_download\Gleditsia_sinensis_scaffold.cds.gz',
        'pep': r'figshare_download\Gleditsia_sinensis_scaffold.pep.gz',
    },
    '3304': {
        'genome': r'alt_assembly\3304_Ormosia_henryi.genome.fa.gz',
        'gff': r'alt_assembly\3304_Ormosia_henryi.gff3.gz',
        'cds': r'alt_assembly\3304_Ormosia_henryi.cds.fa.gz',
        'pep': r'alt_assembly\3304_Ormosia_henryi.pep.fa.gz',
    },
    '5768': {
        'genome': r'GCF_000741045.1_Vradiata_ver6_genomic.fna.gz',
        'gff': r'GCF_000741045.1_Vradiata_ver6_genomic.gff.gz',
        'cds': r'GCF_000741045.1_Vradiata_ver6_cds_from_genomic.fna.gz',
        'pep': r'GCF_000741045.1_Vradiata_ver6_protein.faa.gz',
    },
}

# manual_annotation bundles that ARE self-contained and must stay.
KEEP_BUNDLE = {
    '6': 'manual bundle 194/206 GFF seqids in genome, 100% pairing_overlap',
    '646': 'manual bundle 173/177 GFF seqids in genome',
    '1125': 'manual bundle 42/43 GFF seqids in genome (Phytozome v13)',
    '1239': 'top alt assembly vs GFF 462/573 shared',
    '1241': 'top alt assembly vs GFF 415/418 shared',
    '1245': 'top alt assembly vs GFF 479/814 shared',
    '1246': 'top alt assembly vs GFF 170/533 shared',
    '1624': 'top genome vs GFF 24/49 shared',
    '2535': 'top genome vs GFF 1122/1292 shared',
    '2740': 'top genome vs GFF 43/243 shared',
    '2823': 'top genome vs GFF 78/728 shared',
    '2990': 'top genome vs GFF 98/269 shared',
    '3060': 'top genome vs GFF 485/1784 shared',
    '3304': 'manual bundle genome 327/327 GFF seqids = 100%, self-contained (manifest)',
    '4200': 'manual bundle 387/3000 GFF seqids in genome',
    '4353': 'top genome vs GFF 642/889 shared',
    '5436': 'manual bundle 20/20 GFF seqids in genome',
    '5789': 'manual bundle 56/70 GFF seqids in genome',
}


def dir_size(path):
    total = 0
    for root, _dirs, files in os.walk(path):
        for name in files:
            try:
                total += os.path.getsize(os.path.join(root, name))
            except OSError:
                pass
    return total


def file_count(path):
    n = 0
    for _root, _dirs, files in os.walk(path):
        n += len(files)
    return n


def read_tsv(path):
    with open(path, encoding='utf-8-sig', newline='') as handle:
        return list(csv.DictReader(handle, delimiter='\t'))


def write_tsv(path, rows, fields):
    with open(path, 'w', encoding='utf-8', newline='') as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter='\t',
                                extrasaction='ignore')
        writer.writeheader()
        writer.writerows(rows)


def main():
    validity = read_tsv(VALID)
    audit = {r['showid']: r for r in read_tsv(AUDIT)}
    dir_map = {sid: r.get('dir', '') for sid, r in audit.items()}

    no_annot = [r for r in validity
                if r['status'].startswith('genome_only') and not (r.get('gff_type') or '').strip()]
    no_annot_ids = {r['showid'] for r in no_annot}
    print('no_annotation:', len(no_annot_ids), 'inaccurate:', len(INACCURATE))
    dry = '--execute' not in sys.argv
    write_disp = dry is False or '--refresh' in sys.argv
    print('mode:', 'DRY-RUN' if dry else 'EXECUTE')

    # sanity: no overlap
    overlap = no_annot_ids & set(INACCURATE)
    assert not overlap, overlap

    stamp = datetime.datetime.now().strftime('%Y%m%d_%H%M%S')
    os.makedirs(ARCH, exist_ok=True)
    manifest = []
    disposition = []
    moved = 0
    missing = []

    for row in validity:
        sid = row['showid']
        species = row['species']
        d = dir_map.get(sid, '')
        path = os.path.join(BASE, d) if d else ''
        action = 'keep'
        category = ''
        reason = ''
        evidence = ''
        moved_to = ''

        if sid in no_annot_ids:
            action = 'quarantine'
            category = 'no_annotation'
            reason = '仅基因组，无任何 GFF/CDS/PEP 注释'
            evidence = 'validation: status=%s, gff_type empty' % row['status']
        elif sid in INACCURATE:
            action = 'quarantine'
            category = 'inaccurate_pairing'
            reason = '跨来源注释与基因组 0 个 seqid 重叠，注释不可用'
            evidence = INACCURATE[sid]
        elif (row.get('gff_type') or '').startswith('simple5') and \
                (row.get('cds') or '') not in ('', 'none') and \
                (row.get('pep') or '') not in ('', 'none') and \
                (row.get('genome') or '') not in ('', 'none'):
            action = 'keep'
            category = 'complete_simple5'
            reason = '5 列 GFF + cds/pep 三件套齐，管线原生支持 simplified5'
        elif (row.get('gff_type') or '').startswith('simple5') and \
                (row.get('cds') or '') not in ('', 'none') and \
                (row.get('pep') or '') not in ('', 'none'):
            action = 'keep'
            category = 'annotation_only_simple5'
            reason = '5 列 GFF + cds/pep 有注释，但缺 genome，不能按完整处理'
        elif sid in FIX_BUNDLE:
            action = 'keep'
            category = 'fixed_bundle'
            reason = '同目录 genome+gff+cds+pep 四件套 100% seqid 配对，重建注册路径'
            b = FIX_BUNDLE[sid]
            evidence = 'same-dir bundle; genome=%s; gff=%s' % (b['genome'], b['gff'])
            row['fix_genome'] = b['genome']
            row['fix_gff'] = b['gff']
            row['fix_cds'] = b['cds']
            row['fix_pep'] = b['pep']
        elif sid in KEEP_BUNDLE:
            action = 'keep'
            category = 'keep_bundle'
            reason = '同包/顶层配对有重叠，注释可用'
            evidence = KEEP_BUNDLE[sid]
        elif row['status'].startswith('no_data'):
            action = 'keep'
            category = 'placeholder_no_data'
            reason = '空目录占位，待补数据；本轮不删'
        elif row['status'] == 'annotation_only':
            action = 'keep'
            category = 'annotation_only'
            reason = 'gff+cds+pep 有注释、缺 genome，WGDI 可用'
        elif row['status'] == 'partial':
            action = 'keep'
            category = 'partial_review'
            reason = '仅 gff、缺 cds/pep，暂不视为可用，待复核'

        disposition.append({
            'showid': sid, 'species_code': row['code'], 'species': species,
            'dir': d, 'status_before': row['status'], 'gff_type': row.get('gff_type', ''),
            'action': action, 'category': category, 'reason': reason, 'evidence': evidence,
            'fix_genome': row.get('fix_genome', ''), 'fix_gff': row.get('fix_gff', ''),
            'fix_cds': row.get('fix_cds', ''), 'fix_pep': row.get('fix_pep', ''),
        })

        if action != 'quarantine':
            continue
        if not d or not os.path.isdir(path):
            missing.append({'showid': sid, 'species': species, 'dir': d, 'reason': 'directory not found'})
            continue

        target_dir = os.path.join(ARCH, category)
        target = os.path.join(target_dir, d)
        if os.path.exists(target):
            target = target + '_' + stamp
        n_files = file_count(path)
        n_bytes = dir_size(path)
        if dry:
            moved += 1
            moved_to = '(dry-run) ' + target
            manifest.append({
                'showid': sid, 'species_code': row['code'], 'species': species,
                'category': category, 'reason': reason, 'evidence': evidence,
                'dir_name': d, 'file_count': n_files, 'size_bytes': n_bytes,
                'moved_to': moved_to, 'moved_at': stamp,
            })
            print('DRY', sid, species, category, n_files, 'files',
                  round(n_bytes / 1024 / 1024, 1), 'MB')
            continue
        os.makedirs(target_dir, exist_ok=True)
        shutil.move(path, target)
        moved += 1
        moved_to = target
        manifest.append({
            'showid': sid, 'species_code': row['code'], 'species': species,
            'category': category, 'reason': reason, 'evidence': evidence,
            'dir_name': d, 'file_count': n_files, 'size_bytes': n_bytes,
            'moved_to': target, 'moved_at': stamp,
        })
        print('moved', sid, species, n_files, 'files', round(n_bytes / 1024 / 1024, 1), 'MB')

    if write_disp:
        write_tsv(DISP, disposition,
                  ['showid', 'species_code', 'species', 'dir', 'status_before', 'gff_type',
                   'action', 'category', 'reason', 'evidence',
                   'fix_genome', 'fix_gff', 'fix_cds', 'fix_pep'])
    if not dry:
        write_tsv(MANI, manifest,
                  ['showid', 'species_code', 'species', 'category', 'reason', 'evidence',
                   'dir_name', 'file_count', 'size_bytes', 'moved_to', 'moved_at'])

    print('quarantined:', moved)
    print('missing:', len(missing))
    for item in missing:
        print('MISSING', item)
    print('total size GB:', round(sum(int(m['size_bytes']) for m in manifest) / 1024 ** 3, 2))
    print('disposition:', DISP)
    print('manifest:', MANI)


if __name__ == '__main__':
    main()
