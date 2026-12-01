# -*- coding: utf-8 -*-
"""Quarantine organelle/viral junk sets and create missing species directories."""
import csv, os, shutil, hashlib, datetime

BASE = r'D:\lab-task\01_DATA_DOWNLOAD\data\downloads'
INV = r'D:\lab-task\01_DATA_DOWNLOAD\resources\download_inventory.tsv'
CAND = r'D:\lab-task\90_WORKBENCH\organelle_junk_candidates.tsv'
QROOT = r'D:\lab-task\99_ARCHIVE\organelle_junk_20261123'
MANI = r'D:\lab-task\07_REPORTS\organelle_junk_quarantine_manifest_20261123.tsv'
MISS_MANI = r'D:\lab-task\07_REPORTS\missing_directories_created_20261123.tsv'


def sha256(path):
    h = hashlib.sha256()
    with open(path, 'rb') as f:
        for b in iter(lambda: f.read(1 << 20), b''):
            h.update(b)
    return h.hexdigest()


def main():
    os.makedirs(QROOT, exist_ok=True)
    moved = 0
    total = 0
    rows_out = []
    with open(CAND, encoding='utf-8') as f:
        for r in csv.DictReader(f, delimiter='\t'):
            d, pre, why = r['dir'], r['prefix'], r['reason']
            files = r['files'].split('|')
            for rel in files:
                src = os.path.join(BASE, d, rel)
                if not os.path.exists(src):
                    continue
                dst = os.path.join(QROOT, d, rel)
                os.makedirs(os.path.dirname(dst), exist_ok=True)
                size = os.path.getsize(src)
                digest = sha256(src)
                shutil.move(src, dst)
                moved += 1
                total += size
                rows_out.append([d, pre, why, rel, size, digest, dst])
    with open(MANI, 'w', encoding='utf-8', newline='') as f:
        w = csv.writer(f, delimiter='\t')
        w.writerow(['species_dir', 'prefix', 'reason', 'original_relpath', 'size_bytes', 'sha256', 'quarantine_path'])
        w.writerows(rows_out)
    print(f'moved {moved} files, {total/1024**2:.3f} MB -> {QROOT}')
    print('manifest:', MANI)

    # create missing directories
    inv = list(csv.DictReader(open(INV, encoding='utf-8-sig'), delimiter='\t'))
    existing = [x for x in os.listdir(BASE) if os.path.isdir(os.path.join(BASE, x))]
    created = []
    for r in inv:
        sid = r['showid']
        if any(x.startswith(sid + '_') for x in existing):
            continue
        name = f"{sid}_{r['Order']}_{r['Family']}({r['Species']})"
        p = os.path.join(BASE, name)
        os.makedirs(p, exist_ok=True)
        with open(os.path.join(p, '_STATUS.txt'), 'w', encoding='utf-8') as f:
            f.write('数据缺失（四件套 genome/gff/cds/pep 均无）。\n')
            f.write('此目录由 2026-11-23 完整度审计补建，仅作占位；待下载后放入原始文件。\n')
        created.append([sid, r['species_code'], r['Species'], name])
    with open(MISS_MANI, 'w', encoding='utf-8', newline='') as f:
        w = csv.writer(f, delimiter='\t')
        w.writerow(['showid', 'code', 'species', 'directory_created'])
        w.writerows(created)
    print(f'created {len(created)} missing dirs; manifest: {MISS_MANI}')


if __name__ == '__main__':
    main()
