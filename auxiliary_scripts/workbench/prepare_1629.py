# -*- coding: utf-8 -*-
import os, gzip, time, sys

d = r'D:\lab-task\01_DATA_DOWNLOAD\data\downloads\1629_Fabales_Fabaceae(Dalbergia odorifera)'
genome = os.path.join(d, 'Dod.genome.chr.fa')
gff = os.path.join(d, 'Dalbergia_odorifera.gff.gz')
cds = os.path.join(d, 'Dalbergia_odorifera.cds.fa.gz')
pep = os.path.join(d, 'Dalbergia_odorifera.pro.fa.gz')
prefix = 'Dalbergia_odorifera'

for _ in range(600):
    if os.path.exists(genome) and os.path.getsize(genome) > 600_000_000:
        break
    time.sleep(10)
else:
    raise SystemExit('genome not ready')

# genome headers and lengths
seqs = {}
name = None; buf = []
with open(genome, encoding='utf-8', errors='replace') as f:
    for line in f:
        if line.startswith('>'):
            if name is not None:
                seqs[name] = ''.join(buf).upper()
            name = line[1:].strip().split()[0]; buf = []
        else:
            buf.append(line.strip())
    if name is not None:
        seqs[name] = ''.join(buf).upper()
print('genome', len(seqs), sum(len(v) for v in seqs.values()), flush=True)

# GFF is already 5-col simple5
models = []
with gzip.open(gff, 'rt') as f:
    for line in f:
        if line.startswith('#') or not line.strip(): continue
        p = line.rstrip('\n').split('\t')
        if len(p) < 5: continue
        seqid, s, e, strand, gid = p[0], int(p[1]), int(p[2]), p[3], p[4]
        if seqid in seqs and e <= len(seqs[seqid]):
            models.append((seqid, s, e, strand, gid))
print('models kept', len(models), 'seqids', len(set(m[0] for m in models)), flush=True)
ids = set(m[4] for m in models)

with open(os.path.join(d, prefix + '.genome.fasta'), 'w') as o:
    for seqid in sorted(seqs):
        s = seqs[seqid]
        o.write('>' + seqid + '\n')
        for j in range(0, len(s), 60): o.write(s[j:j+60] + '\n')

with open(os.path.join(d, prefix + '.simple5.gff'), 'w') as o:
    for m in models:
        o.write('%s\t%d\t%d\t%s\t%s\n' % m)

def subset_gz(inp, outp):
    n = 0; writing = False
    with gzip.open(inp, 'rt') as f, open(outp, 'w') as o:
        for line in f:
            if line.startswith('>'):
                mid = line[1:].strip().split()[0]
                writing = mid in ids
                if writing:
                    o.write(line); n += 1
            elif writing:
                o.write(line)
    return n

ncds = subset_gz(cds, os.path.join(d, prefix + '.cds.fa'))
npep = subset_gz(pep, os.path.join(d, prefix + '.pep.fa'))
print('cds', ncds, 'pep', npep, flush=True)

# stats
n = atg = frame = stop = 0
name = None; buf = []
def check():
    global n, atg, frame, stop
    if name is None: return
    s = ''.join(buf).upper(); n += 1
    if s.startswith('ATG'): atg += 1
    if len(s) % 3: frame += 1
    aa = ''.join({'TAA':'*','TAG':'*','TGA':'*'}.get(s[i:i+3], 'X') for i in range(0, len(s)-2, 3))
    if '*' in aa[:-1]: stop += 1
with open(os.path.join(d, prefix + '.cds.fa')) as f:
    for line in f:
        if line.startswith('>'):
            check(); name = line[1:].strip(); buf = []
        else: buf.append(line.strip())
check()
print('stats', {'cds':n, 'atg':atg, 'non_atg':n-atg, 'frame':frame, 'internal_stop':stop}, flush=True)
print('sizes', [(os.path.basename(p), os.path.getsize(p)) for p in [os.path.join(d,prefix+'.genome.fasta'), os.path.join(d,prefix+'.simple5.gff'), os.path.join(d,prefix+'.cds.fa'), os.path.join(d,prefix+'.pep.fa')]], flush=True)
