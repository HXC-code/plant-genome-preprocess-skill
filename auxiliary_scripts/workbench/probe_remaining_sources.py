# -*- coding: utf-8 -*-
"""Probe all remaining problem species across NCBI / CoGe / PGDD / Ensembl."""
import csv, json, os, re, time, urllib.parse, urllib.request

WL = r'D:\lab-task\07_REPORTS\problem_species_78_worklist_20261123.tsv'
OUT = r'D:\lab-task\07_REPORTS\source_probe_remaining_20261123.tsv'


def get_json(url, timeout=45, retries=2):
    for i in range(retries):
        try:
            return json.load(urllib.request.urlopen(url, timeout=timeout))
        except Exception:
            if i == retries - 1:
                return None
            time.sleep(2)
    return None


def get_text(url, timeout=45, retries=2):
    for i in range(retries):
        try:
            return urllib.request.urlopen(url, timeout=timeout).read().decode('utf-8', 'replace')
        except Exception:
            if i == retries - 1:
                return ''
            time.sleep(2)
    return ''


# PGDD full list
pgdd = []
html = get_text('https://plantgenome.uga.edu/genomes', timeout=90, retries=3)
for m in re.finditer(r'<a[^>]+href="/genome-by-species/([^"]+)"[^>]*>(.*?)</a>', html, re.S):
    pgdd.append((m.group(1), re.sub('<[^>]+>', '', m.group(2)).strip()))
print('pgdd entries', len(pgdd))

rows = list(csv.DictReader(open(WL, encoding='utf-8'), delimiter='\t'))
# Completed or already annotation-only? Probe all whose current status not complete
val_path = r'D:\lab-task\07_REPORTS\annotation_validity_corrected_20261123.tsv'
val = {r['showid']: r['status'] for r in csv.DictReader(open(val_path, encoding='utf-8'), delimiter='\t')}
remaining = [r for r in rows if val.get(r['showid']) not in ('complete', 'complete_simple5')]

out_rows = []
for idx, r in enumerate(remaining, 1):
    sid = r['showid']; sp = r['species']; acc = (r.get('accession') or '').strip()
    ncbi = 'no_accession'
    if acc.startswith('GCA_') or acc.startswith('GCF_'):
        d = get_json('https://api.ncbi.nlm.nih.gov/datasets/v2/genome/accession/%s/download_summary' % acc)
        if d:
            files = [k for k, v in (d.get('available_files') or {}).items() if v]
            has = [k for k in ('genome_gff', 'cds_fasta', 'prot_fasta', 'rna_fasta') if k in files]
            ncbi = 'annotated:' + ','.join(has) if has else 'genome_only'
        else:
            ncbi = 'api_fail'

    # CoGe
    cg = get_json('https://genomevolution.org/coge/api/v1/genomes/search/' + urllib.parse.quote(sp))
    coge_hits = []
    if cg:
        for g in (cg.get('genomes') or [])[:6]:
            gid = g.get('id')
            meta = get_json('https://genomevolution.org/coge/api/v1/genomes/%s' % gid)
            if meta:
                genes = sum(c.get('gene_count', 0) for c in (meta.get('chromosomes') or []))
                cdsn = sum(c.get('CDS_count', 0) for c in (meta.get('chromosomes') or []))
                coge_hits.append('%s:g%d/c%d' % (gid, genes, cdsn))
    coge = ';'.join(coge_hits) if coge_hits else '0'

    # PGDD exact-ish match: species words contained in label
    genus = sp.split()[0]
    epithet = sp.split()[1] if len(sp.split()) > 1 else ''
    pg = []
    for ab, label in pgdd:
        lab = label.lower()
        if genus.lower() in lab:
            pg.append('%s=%s' % (ab, label))
    pgdd_s = ';'.join(pg[:8]) if pg else '0'

    # Ensembl GCA path
    ens = 'n/a'
    m = re.match(r'GCA_(\d{3})(\d{3})(\d{3})\.(\d+)', acc)
    if m:
        path = 'https://ftp.ebi.ac.uk/pub/ensemblorganisms/GCA/%s/%s/%s/%s/ensembl/' % (m.group(1), m.group(2), m.group(3), m.group(4))
        try:
            r2 = urllib.request.urlopen(path, timeout=25)
            ens = 'exists'
        except Exception as e:
            if isinstance(e, urllib.error.HTTPError):
                ens = 'http_%d' % e.code
            else:
                ens = 'conn_fail'

    out_rows.append({
        'showid': sid, 'species': sp, 'accession': acc,
        'ncbi': ncbi, 'coge': coge, 'pgdd': pgdd_s, 'ensembl': ens,
        'category': r['category'], 'missing': r['missing'],
    })
    print('%d/%d %s %s ncbi=%s coge=%s pgdd=%s ens=%s' % (idx, len(remaining), sid, sp, ncbi, coge, pgdd_s[:40], ens))

with open(OUT, 'w', encoding='utf-8', newline='') as fh:
    w = csv.DictWriter(fh, fieldnames=['showid', 'species', 'accession', 'ncbi', 'coge', 'pgdd', 'ensembl', 'category', 'missing'], delimiter='\t', lineterminator='\n')
    w.writeheader(); w.writerows(out_rows)
print('written', OUT, len(out_rows))
