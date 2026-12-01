# -*- coding: utf-8 -*-
"""Create corrected annotation-validity table after cleanup."""
import csv

VALID = r'D:\lab-task\07_REPORTS\annotation_validity_20261123.tsv'
DISP = r'D:\lab-task\07_REPORTS\species_disposition_20261123.tsv'
OUT = r'D:\lab-task\07_REPORTS\annotation_validity_corrected_20261123.tsv'


def main():
    with open(VALID, encoding='utf-8-sig', newline='') as handle:
        valid = list(csv.DictReader(handle, delimiter='\t'))
    with open(DISP, encoding='utf-8-sig', newline='') as handle:
        disp = {r['showid']: r for r in csv.DictReader(handle, delimiter='\t')}

    rows = []
    counts = {}
    for row in valid:
        d = disp[row['showid']]
        cat = d['category']
        if d['action'] == 'quarantine':
            status = 'excluded_' + ('no_annotation' if cat == 'no_annotation' else 'inaccurate_pairing')
        elif cat == 'fixed_bundle':
            status = 'complete_bundle_repaired'
        elif cat == 'complete_simple5':
            status = 'complete_simple5'
        elif cat == 'annotation_only_simple5':
            status = 'annotation_only_simple5'
        elif cat == 'keep_bundle':
            status = 'complete_bundle_verified'
        elif cat == 'placeholder_no_data':
            status = 'no_data'
        elif cat == 'annotation_only':
            status = 'annotation_only'
        elif cat == 'partial_review':
            status = 'partial'
        else:
            status = 'complete'
        counts[status] = counts.get(status, 0) + 1
        out = dict(row)
        out['status_before'] = row['status']
        out['status'] = status
        out['action'] = d['action']
        out['category'] = cat
        out['note'] = d['reason'] + ('; ' + d['evidence'] if d['evidence'] else '')
        rows.append(out)

    fields = list(dict.fromkeys(list(valid[0].keys()) + ['status_before', 'action', 'category']))
    with open(OUT, 'w', encoding='utf-8', newline='') as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter='\t', extrasaction='ignore')
        writer.writeheader()
        writer.writerows(rows)

    for key in sorted(counts, key=lambda k: (-counts[k], k)):
        print('%-32s %d' % (key, counts[key]))
    print('written', OUT)


if __name__ == '__main__':
    main()
