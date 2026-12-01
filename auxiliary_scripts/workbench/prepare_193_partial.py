# -*- coding: utf-8 -*-
import os, re, sys
from collections import defaultdict

d = r'D:\lab-task\01_DATA_DOWNLOAD\data\downloads\193_Fabales_Fabaceae(Ammopiptanthus nanus)'
genome_in = os.path.join(d, 'final.genome.fasta')
gff_in = os.path.join(d, 'EVM.final.gene.gff3')
cds_in = os.path.join(d, 'EVM.final.gene.gff3.cds.fa')
pep_in = os.path.join(d, 'EVM.final.gene.gff3.pep.fa')
prefix = 'Ammopiptanthus_nanus'

# 1) parse GFF mRNA models
mrna = {}; gene_of = {}; gffmax = {}
with open(gff_in, encoding='utf-8', errors='replace') as f:
    for line in f:
        if line.startswith('#') or not line.strip(): continue
        p = line.rstrip('\n').split('\t')
        if len(p) < 9: continue
        seqid, _, typ, start, end, _, strand, _, attrs = p[:9]
        gffmax[seqid] = max(gffmax.get(seqid, 0), int(end))
        a = dict(kv.split('=', 1) for kv in attrs.split(';') if '=' in kv)
        if typ == 'mRNA':
            mid = a.get('ID', '')
            if mid:
                mrna[mid] = (seqid, int(start), int(end), strand)
                gene_of[mid] = a.get('Parent', '')
print('GFF mRNAs', len(mrna), 'seqids', len(gffmax), flush=True)

# 2) load only genome contigs used by GFF, choose longest record per header
need = set(gffmax)
seqs = {}
with open(genome_in, encoding='utf-8', errors='replace') as f:
    name = None; buf = []
    for line in f:
        if line.startswith('>'):
            if name is not None:
                s = ''.join(buf).upper()
                if name in need and (name not in seqs or len(s) > len(seqs[name])):
                    seqs[name] = s
            name = line[1:].strip().split()[0]; buf = []
        else:
            buf.append(line.strip())
    if name is not None:
        s = ''.join(buf).upper()
        if name in need and (name not in seqs or len(s) > len(seqs[name])):
            seqs[name] = s
print('genome kept', len(seqs), 'bp', sum(len(s) for s in seqs.values()), flush=True)

# 3) keep mRNAs whose seqid exists and end <= seq length
keep = {}
for mid, (seqid, s, e, strand) in mrna.items():
    if seqid in seqs and e <= len(seqs[seqid]):
        keep[mid] = (seqid, s, e, strand)
print('kept mRNAs', len(keep), 'dropped', len(mrna)-len(keep), flush=True)
print('seqids kept', len(set(x[0] for x in keep.values())), flush=True)

# 4) write genome (only kept seqids), simple5, cds/pep subset
used = set(x[0] for x in keep.values())
with open(os.path.join(d, prefix + '.genome.fasta'), 'w') as o:
    for seqid in sorted(used):
        s = seqs[seqid]
        o.write('>' + seqid + '\n')
        for j in range(0, len(s), 60): o.write(s[j:j+60] + '\n')

with open(os.path.join(d, prefix + '.simple5.gff'), 'w') as o:
    for mid, (seqid, s, e, strand) in keep.items():
        o.write('%s\t%d\t%d\t%s\t%s\n' % (seqid, s, e, strand, mid))

def subset_fa(inp, outp):
    n = 0; writing = False
    with open(inp, encoding='utf-8', errors='replace') as f, open(outp, 'w') as o:
        for line in f:
            if line.startswith('>'):
                mid = line[1:].strip().split()[0]
                writing = mid in keep
                if writing:
                    o.write(line); n += 1
            elif writing:
                o.write(line)
    return n

ncds = subset_fa(cds_in, os.path.join(d, prefix + '.cds.fa'))
npep = subset_fa(pep_in, os.path.join(d, prefix + '.pep.fa'))
print('cds', ncds, 'pep', npep, flush=True)

# 5) stats
cds_path = os.path.join(d, prefix + '.cds.fa')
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
with open(cds_path) as f:
    for line in f:
        if line.startswith('>'):
            check(); name = line[1:].strip(); buf = []
        else: buf.append(line.strip())
check()
print('stats', {'cds':n, 'atg':atg, 'non_atg':n-atg, 'frame':frame, 'internal_stop':stop}, flush=True)
print('sizes', [(os.path.basename(p), os.path.getsize(p)) for p in [os.path.join(d,prefix+'.genome.fasta'), os.path.join(d,prefix+'.simple5.gff'), cds_path, os.path.join(d,prefix+'.pep.fa')]], flush=True)
