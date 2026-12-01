# -*- coding: utf-8 -*-
"""Inspect GFF seqids/headers for batch-1 species."""
import csv
import gzip
import os

WORK = r'D:\lab-task\07_REPORTS\problem_species_78_worklist_20261123.tsv'
OUT = r'D:\lab-task\07_REPORTS\batch1_gff_probe_20261123.tsv'
BASE = r'D:\lab-task\01_DATA_DOWNLOAD\data\downloads'
ARCH = r'D:\lab-task\99_ARCHIVE\excluded_species_20261123'


def open_text(path):
    if path.lower().endswith('.gz'):
        return gzip.open(path, 'rt', encoding='utf-8', errors='replace')
    return open(path, encoding='utf-8', errors='replace')


def find_gff(root):
    for cur, _dirs, files in os.walk(root):
        for name in files:
            low = name.lower()
            if ('gff' in low or low.endswith('.gff3')) and low.endswith(('.gz', '.gff', '.gff3')):
                return os.path.join(cur, name)
    return ''


def main():
    with open(WORK, encoding='utf-8-sig', newline='') as handle:
        rows = [r for r in csv.DictReader(handle, delimiter='\t') if r['batch'] == '1']
    out = []
    for r in rows:
        root = r['root']
        gff = find_gff(root) if os.path.isdir(root) else ''
        seqids = []
        feats = {}
        comments = []
        nlines = 0
        if gff:
            with open_text(gff) as handle:
                for line in handle:
                    if line.startswith('#'):
                        if len(comments) < 5:
                            comments.append(line.strip()[:200])
                        continue
                    if not line.strip():
                        continue
                    nlines += 1
                    f = line.split('\t')
                    if len(f) < 9:
                        continue
                    if f[0] not in seqids and len(seqids) < 12:
                        seqids.append(f[0])
                    feats[f[2]] = feats.get(f[2], 0) + 1
        out.append({
            'showid': r['showid'], 'species': r['species'], 'category': r['category'],
            'gff': gff.replace(root + os.sep, '') if gff else '',
            'n_lines': nlines, 'features': ';'.join('%s:%s' % (k, v) for k, v in sorted(feats.items())),
            'seqid_sample': ','.join(seqids),
            'comments': ' | '.join(comments),
        })
        print('\n##', r['showid'], r['species'])
        print('gff', gff)
        print('features', feats)
        print('seqids', seqids)
        print('comments', comments)
    with open(OUT, 'w', encoding='utf-8', newline='') as handle:
        fields = ['showid', 'species', 'category', 'gff', 'n_lines', 'features', 'seqid_sample', 'comments']
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter='\t')
        writer.writeheader()
        writer.writerows(out)
    print('\nwritten', OUT)


if __name__ == '__main__':
    main()
