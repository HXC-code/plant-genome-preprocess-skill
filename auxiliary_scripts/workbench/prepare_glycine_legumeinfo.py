# -*- coding: utf-8 -*-
import gzip, os, sys

sid, sp, genome_in, gff_in, outdir = sys.argv[1:6]
prefix = sp.replace(' ', '_')
fa_out = os.path.join(outdir, prefix + '.genome.fasta')
gff5 = os.path.join(outdir, prefix + '.simple5.gff')
cds_out = os.path.join(outdir, prefix + '.cds.fa')
pep_out = os.path.join(outdir, prefix + '.pep.fa')

# read genome
recs = []
name = None; buf = []
opener = gzip.open if genome_in.endswith('.gz') else open
with opener(genome_in, 'rt') as f:
    for line in f:
        line = line.rstrip('\n')
        if line.startswith('>'):
            if name is not None: recs.append((name, ''.join(buf)))
            name = line[1:].strip(); buf = []
        else:
            buf.append(line.strip())
if name is not None: recs.append((name, ''.join(buf)))
lengths = {h: len(s) for h, s in recs}
seqs = {h: s.upper() for h, s in recs}

# gff
mrnas = {}; cds = {}; genes = 0; gffmax = {}
with gzip.open(gff_in, 'rt') as f:
    for line in f:
        if line.startswith('#') or not line.strip(): continue
        p = line.rstrip('\n').split('\t')
        if len(p) < 9: continue
        seqid, src, typ, start, end, score, strand, phase, attrs = p
        if typ in ('gene', 'mRNA', 'CDS'):
            gffmax[seqid] = max(gffmax.get(seqid, 0), int(end))
        a = dict(kv.split('=', 1) for kv in attrs.split(';') if '=' in kv)
        if typ == 'gene':
            genes += 1
        elif typ == 'mRNA':
            mrnas[a['ID']] = (seqid, int(start), int(end), strand)
        elif typ == 'CDS':
            cds.setdefault(a['Parent'], []).append((int(start), int(end), int(phase)))
print('genome seqs', len(seqs), 'bp', sum(lengths.values()))
print('genes', genes, 'mRNAs', len(mrnas), 'CDS parents', len(cds))

# map gff seqid to genome header by nearest length
mapping = {}
used = set()
for gid, mx in gffmax.items():
    cands = [(abs(L - mx), h, L) for h, L in lengths.items() if h not in used]
    cands.sort()
    d, h, L = cands[0]
    if d > max(1000, mx * 0.01):
        raise SystemExit('no close genome seq for %s max %d best %s len %d diff %d' % (gid, mx, h, L, d))
    mapping[gid] = h; used.add(h)
    print('MAP', gid, '<-', h[:60], 'gffmax', mx, 'len', L, 'diff', d)
missing = set(mrnas[i][0] for i in mrnas) - set(mapping)
print('mapped', len(mapping), 'missing', len(missing))

# write renamed genome
with open(fa_out, 'w') as o:
    for gid in sorted(mapping, key=lambda x: (x.split('Chr')[-1].zfill(3) if 'Chr' in x else x)):
        s = seqs[mapping[gid]]
        o.write('>' + gid + '\n')
        for j in range(0, len(s), 60): o.write(s[j:j+60] + '\n')

with open(gff5, 'w') as o:
    for mid, (seqid, s, e, strand) in mrnas.items():
        o.write('%s\t%d\t%d\t%s\t%s\n' % (seqid, s, e, strand, mid))

comp = str.maketrans('ACGTN', 'TGCAN')
table = {
'TTT':'F','TTC':'F','TTA':'L','TTG':'L','CTT':'L','CTC':'L','CTA':'L','CTG':'L',
'ATT':'I','ATC':'I','ATA':'I','ATG':'M','GTT':'V','GTC':'V','GTA':'V','GTG':'V',
'TCT':'S','TCC':'S','TCA':'S','TCG':'S','CCT':'P','CCC':'P','CCA':'P','CCG':'P',
'ACT':'T','ACC':'T','ACA':'T','ACG':'T','GCT':'A','GCC':'A','GCA':'A','GCG':'A',
'TAT':'Y','TAC':'Y','TAA':'*','TAG':'*','CAT':'H','CAC':'H','CAA':'Q','CAG':'Q',
'AAT':'N','AAC':'N','AAA':'K','AAG':'K','GAT':'D','GAC':'D','GAA':'E','GAG':'E',
'TGT':'C','TGC':'C','TGA':'*','TGG':'W','CGT':'R','CGC':'R','CGA':'R','CGG':'R',
'AGT':'S','AGC':'S','AGA':'R','AGG':'R','GGT':'G','GGC':'G','GGA':'G','GGG':'G'}
def rc(s): return s.translate(comp)[::-1]

def get_cds(mid):
    segs = cds.get(mid, [])
    if not segs: return None
    seqid, ms, me, strand = mrnas[mid]
    segs.sort()
    if strand == '-': segs = segs[::-1]
    parts = []
    for i, (s, e, ph) in enumerate(segs):
        piece = seqs[mapping[seqid]][s-1:e]
        if strand == '-': piece = rc(piece)
        if i == 0 and ph: piece = piece[ph:]
        parts.append(piece)
    return ''.join(parts)

stats = {'ok':0,'no_cds':0,'bad_start':0,'internal_stop':0,'frame':0}
with open(cds_out,'w') as cf, open(pep_out,'w') as pf:
    for mid in mrnas:
        s = get_cds(mid)
        if s is None: stats['no_cds'] += 1; continue
        s = s.upper()
        aa = ''.join(table.get(s[i:i+3], 'X') for i in range(0, len(s)-2, 3))
        if not s.startswith('ATG'): stats['bad_start'] += 1
        if len(s) % 3: stats['frame'] += 1
        if '*' in aa[:-1]: stats['internal_stop'] += 1
        if s.startswith('ATG') and len(s)%3==0: stats['ok'] += 1
        cf.write('>%s\n' % mid)
        for j in range(0,len(s),60): cf.write(s[j:j+60]+'\n')
        pf.write('>%s\n' % mid)
        for j in range(0,len(aa),60): pf.write(aa[j:j+60]+'\n')
print('stats', stats)
print('sizes', [(os.path.basename(p), os.path.getsize(p)) for p in (fa_out,gff5,cds_out,pep_out)])
