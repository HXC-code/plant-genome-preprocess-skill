# -*- coding: utf-8 -*-
"""Validate GFF content (gene vs repeat vs simple5) and genome-GFF seqid pairing."""
import csv, os, gzip, re

BASE = r'D:\lab-task\01_DATA_DOWNLOAD\data\downloads'
INV = r'D:\lab-task\01_DATA_DOWNLOAD\resources\download_inventory.tsv'
OUT = r'D:\lab-task\07_REPORTS\annotation_validity_20261123.tsv'
ROLES = ['genome', 'gff', 'cds', 'pep']


def gz_open(p):
    return gzip.open(p, 'rt', encoding='utf-8', errors='ignore') if p.lower().endswith('.gz') else open(p, 'rt', encoding='utf-8', errors='ignore')


def classify_name(name):
    n = name.lower()
    if '.gbff' in n:
        return 'gbff'
    if '.gtf' in n:
        return 'gtf'
    if '.gff' in n or '.gff3' in n:
        return 'gff'
    if 'cds' in n or 'coding' in n:
        return 'cds'
    if 'protein' in n or '.faa' in n or '.pep' in n or 'pro.fa' in n:
        return 'pep'
    if 'rna' in n or 'cdna' in n:
        return 'rna'
    if re.search(r'\.(fa|fasta|fna|fas)(\.gz)?$', n):
        return 'genome'
    return 'other'


def gff_type(p):
    lines, gene, repeat, cols9, cols5 = 0, 0, 0, 0, 0
    seqids = []
    try:
        with gz_open(p) as f:
            for line in f:
                if line.startswith('#') or not line.strip():
                    continue
                lines += 1
                parts = line.rstrip('\n').split('\t')
                if len(parts) >= 9:
                    cols9 += 1
                    feat = parts[2].lower()
                    if feat in ('gene', 'mrna', 'cds', 'exon'):
                        gene += 1
                    if feat in ('similarity', 'repeat_region', 'transposable_element'):
                        repeat += 1
                elif len(parts) == 5:
                    cols5 += 1
                if len(seqids) < 30 and parts and parts[0] not in seqids:
                    seqids.append(parts[0])
                if lines >= 3000:
                    break
    except Exception:
        return 'unreadable', [], 0
    if gene > 0:
        return 'gene', seqids, gene
    if repeat > 0:
        return 'repeat', seqids, repeat
    if cols5 > 0 and cols9 == 0:
        return 'simple5', seqids, cols5
    return 'unknown', seqids, 0


def genome_headers(p, max_headers=20, max_bytes=40 * 1024**2):
    out, nbytes = [], 0
    try:
        with gz_open(p) as f:
            for line in f:
                nbytes += len(line)
                if line.startswith('>'):
                    out.append(line[1:].split()[0])
                    if len(out) >= max_headers:
                        break
                if nbytes > max_bytes:
                    break
    except Exception:
        pass
    return out


def norm(x):
    x = x.lower()
    x = re.sub(r'^(chr|chromosome|scaffold|contig)[_\-]?', '', x)
    x = re.sub(r'\.\d+$', '', x)
    return x.lstrip('0')


def main():
    rows = list(csv.DictReader(open(INV, encoding='utf-8-sig'), delimiter='\t'))
    dirs = [d for d in os.listdir(BASE) if os.path.isdir(os.path.join(BASE, d))]
    out = []
    for r in rows:
        sid = r['showid']
        d = next((x for x in dirs if x.startswith(sid + '_')), None)
        rec = {'showid': sid, 'code': r['species_code'], 'species': r['Species'], 'dir': d or '',
               'genome': '', 'gff': '', 'gff_type': '', 'cds': '', 'pep': '', 'pair': '', 'status': '', 'note': ''}
        if not d:
            rec['status'] = 'no_directory'
            out.append(rec)
            continue
        dp = os.path.join(BASE, d)
        files = [os.path.join(rt, f) for rt, _, fs in os.walk(dp) for f in fs]
        # genome candidates
        gcs = []
        for p in files:
            if classify_name(os.path.basename(p)) != 'genome':
                continue
            if os.path.getsize(p) < 5 * 1024**2:
                continue
            gcs.append(p)
        g = max(gcs, key=os.path.getsize) if gcs else None
        rec['genome'] = os.path.relpath(g, dp).replace('\\', '/') if g else ''
        # gff candidates: prefer gene type
        by_type = {}
        for p in files:
            if classify_name(os.path.basename(p)) != 'gff':
                continue
            if os.path.getsize(p) < 100 * 1024:
                continue
            t, seqids, cnt = gff_type(p)
            by_type.setdefault(t, []).append((os.path.getsize(p), p, seqids, cnt))
        pick = None
        for t in ('gene',):
            if by_type.get(t):
                pick = max(by_type[t])
        if pick:
            size, p, seqids, cnt = pick
            rec['gff'] = os.path.relpath(p, dp).replace('\\', '/')
            rec['gff_type'] = f'gene({cnt})'
        else:
            rec['gff_type'] = ';'.join(f'{k}:{len(v)}' for k, v in by_type.items())
        # cds/pep
        for role in ('cds', 'pep'):
            cs = [p for p in files if classify_name(os.path.basename(p)) == role and os.path.getsize(p) > 100 * 1024]
            rec[role] = os.path.relpath(max(cs, key=os.path.getsize), dp).replace('\\', '/') if cs else ''
        # pairing
        if g and rec['gff'] and pick:
            gh = genome_headers(g)
            gn = {norm(x) for x in gh}
            gi = {norm(x) for x in seqids}
            inter = gn & gi
            rec['pair'] = 'ok' if inter else ('suspect' if gh and seqids else 'unknown')
            if not inter and gh and seqids:
                rec['note'] = f'genome={gh[0]};gff={seqids[0]}'
        # status
        has_g = bool(g)
        has_a = bool(rec['gff'])
        has_c = bool(rec['cds'])
        has_p = bool(rec['pep'])
        if has_g and has_a and has_c and has_p:
            rec['status'] = 'complete' if rec['pair'] != 'suspect' else 'complete_suspect'
        elif has_a and has_c and has_p:
            rec['status'] = 'annotation_only'
        elif has_g:
            rec['status'] = 'genome_only(no annotation)'
        elif has_a:
            rec['status'] = 'partial'
        else:
            rec['status'] = 'no_data'
        out.append(rec)
    with open(OUT, 'w', encoding='utf-8', newline='') as f:
        w = csv.DictWriter(f, fieldnames=list(out[0].keys()), delimiter='\t')
        w.writeheader()
        w.writerows(out)
    from collections import Counter
    c = Counter(x['status'] for x in out)
    print('total', len(out))
    for k, v in c.most_common():
        print(k, v)
    print('\ncomplete_suspect:')
    for x in out:
        if x['status'] == 'complete_suspect':
            print(f"  {x['code']}({x['showid']}) {x['note']}")
    print('\nOUT', OUT)


if __name__ == '__main__':
    main()
