# -*- coding: utf-8 -*-
import csv, ftplib, os, re, time

base = r'D:\lab-task'
valid = os.path.join(base, '07_REPORTS', 'annotation_validity_corrected_20261123.tsv')
outp = os.path.join(base, '07_REPORTS', 'gwh_probe_remaining_20261123.tsv')
rows = list(csv.DictReader(open(valid, encoding='utf-8'), delimiter='\t'))
skip = {'complete', 'complete_simple5'}
rem = [r for r in rows if r['status'] not in skip]
print('remaining', len(rem))

def norm(s):
    s = s.lower().replace('×', '')
    s = re.sub(r'\b(subsp|var|ssp|cv)\b\.?', '', s)
    s = re.sub(r'[^a-z0-9]+', '_', s)
    return re.sub(r'_+', '_', s).strip('_')

f = ftplib.FTP('download.big.ac.cn', timeout=120)
f.login()
dirs = f.nlst('/gwh/Plants')
print('gwh dirs', len(dirs))

results = []
for r in rem:
    sp = r['species'].strip()
    key = norm(sp)
    # genus_species only
    parts = key.split('_')
    gs = '_'.join(parts[:2])
    matches = []
    for d in dirs:
        nm = norm(os.path.basename(d))
        if nm == gs or nm.startswith(gs + '_'):
            matches.append(d)
    files = []
    for d in matches:
        try:
            fs = f.nlst(d)
        except Exception:
            continue
        for x in fs:
            files.append(x)
    ann = [x for x in files if re.search(r'\.(gff|gff3|gtf)(\.gz)?$', x, re.I) or re.search(r'annotation', os.path.basename(x), re.I)]
    results.append((r['showid'], sp, r['status'], len(matches), ';'.join(matches), len(files), ';'.join(ann)))
    print(r['showid'], sp, 'matches', len(matches), 'ann', len(ann))
f.quit()

with open(outp, 'w', encoding='utf-8', newline='') as o:
    w = csv.writer(o, delimiter='\t')
    w.writerow(['showid', 'species', 'status', 'gwh_match_n', 'gwh_dirs', 'gwh_file_n', 'gwh_annotation_files'])
    w.writerows(results)
print('written', outp)
