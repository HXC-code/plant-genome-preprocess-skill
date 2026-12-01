# -*- coding: utf-8 -*-
import os, re, gzip

dir_ = r'D:\lab-task\01_DATA_DOWNLOAD\data\downloads\4_Fabales_Fabaceae(Abrus cantoniensis)'
fa_in = os.path.join(dir_, 'ncbi_dataset', 'data', 'GCA_024086825.1', 'GCA_024086825.1_ASM2408682v1_genomic.fna')
gff_in = os.path.join(dir_, 'TPG2-15-e20236-s001.gff')
fa_out = os.path.join(dir_, 'Abrus_cantoniensis.genome.fasta')
gff3_out = os.path.join(dir_, 'Abrus_cantoniensis.gff3')
gff5_out = os.path.join(dir_, 'Abrus_cantoniensis.simple5.gff')
cds_out = os.path.join(dir_, 'Abrus_cantoniensis.cds.fa')
pep_out = os.path.join(dir_, 'Abrus_cantoniensis.pep.fa')

# read genome
seqs = {}
name = None
for line in open(fa_in):
    line = line.rstrip('\n')
    if line.startswith('>'):
        name = line[1:].split()[0]
        seqs[name] = []
    else:
        seqs[name].append(line.strip())
seqs = {k: ''.join(v) for k, v in seqs.items()}

# rename map
rename = {}
for i in range(1, 12):
    rename['CM%06d.1' % (44048 + i)] = 'Chr%02d' % i
for i in range(1, 19):
    rename['JAKRVW01%07d.1' % i] = 'Contig%d' % i

# write renamed genome
with open(fa_out, 'w') as out:
    for old, new in rename.items():
        if old not in seqs:
            raise SystemExit('missing fasta seq ' + old)
        s = seqs[old]
        out.write('>' + new + '\n')
        for j in range(0, len(s), 60):
            out.write(s[j:j+60] + '\n')
print('genome sequences', len(rename), 'bp', sum(len(seqs[o]) for o in rename))
seqs = {rename[k]: v for k, v in seqs.items() if k in rename}

# parse gff
genes = {}
mrnas = {}
cds = {}
with open(gff_in) as f:
    for line in f:
        if line.startswith('#') or not line.strip():
            continue
        p = line.rstrip('\n').split('\t')
        if len(p) < 9:
            continue
        seqid, src, typ, start, end, score, strand, phase, attrs = p
        start, end = int(start), int(end)
        a = dict(kv.split('=', 1) for kv in attrs.split(';') if '=' in kv)
        if typ == 'gene':
            genes[a['ID']] = (seqid, start, end, strand, a.get('Name', ''))
        elif typ in ('mRNA', 'transcript'):
            mrnas[a['ID']] = (seqid, start, end, strand, a.get('Parent', ''))
        elif typ == 'CDS':
            cds.setdefault(a['Parent'], []).append((start, end, int(phase)))
print('genes', len(genes), 'mrnas', len(mrnas), 'cds_parents', len(cds))

# write gff3 + simple5
gene2mrna = {}
for mid, (msq, ms, me, mstrand, mparent) in mrnas.items():
    gene2mrna.setdefault(mparent, []).append(mid)
with open(gff3_out, 'w') as o3, open(gff5_out, 'w') as o5:
    for mid, (seqid, start, end, strand, parent) in mrnas.items():
        o5.write('%s\t%d\t%d\t%s\t%s\n' % (seqid, start, end, strand, mid))
    for gid, (seqid, start, end, strand, nm) in genes.items():
        o3.write('%s\tEVM\tgene\t%d\t%d\t.\t%s\t.\tID=%s;\n' % (seqid, start, end, strand, gid))
        for mid in gene2mrna.get(gid, []):
            ms, me, mstrand = mrnas[mid][1], mrnas[mid][2], mrnas[mid][3]
            o3.write('%s\tEVM\tmRNA\t%d\t%d\t.\t%s\t.\tID=%s;Parent=%s;\n' % (seqid, ms, me, mstrand, mid, gid))

# translate
comp = str.maketrans('ACGTNacgtn', 'TGCANtgcan')
table = {
    'TTT':'F','TTC':'F','TTA':'L','TTG':'L','CTT':'L','CTC':'L','CTA':'L','CTG':'L',
    'ATT':'I','ATC':'I','ATA':'I','ATG':'M','GTT':'V','GTC':'V','GTA':'V','GTG':'V',
    'TCT':'S','TCC':'S','TCA':'S','TCG':'S','CCT':'P','CCC':'P','CCA':'P','CCG':'P',
    'ACT':'T','ACC':'T','ACA':'T','ACG':'T','GCT':'A','GCC':'A','GCA':'A','GCG':'A',
    'TAT':'Y','TAC':'Y','TAA':'*','TAG':'*','CAT':'H','CAC':'H','CAA':'Q','CAG':'Q',
    'AAT':'N','AAC':'N','AAA':'K','AAG':'K','GAT':'D','GAC':'D','GAA':'E','GAG':'E',
    'TGT':'C','TGC':'C','TGA':'*','TGG':'W','CGT':'R','CGC':'R','CGA':'R','CGG':'R',
    'AGT':'S','AGC':'S','AGA':'R','AGG':'R','GGT':'G','GGC':'G','GGA':'G','GGG':'G'
}

def revcomp(s):
    return s.translate(comp)[::-1]

def get_cds(mid):
    segs = cds.get(mid, [])
    if not segs:
        return None
    seqid, ms, me, strand, parent = mrnas[mid]
    segs.sort()
    if strand == '-':
        segs = segs[::-1]
    parts = []
    for s, e, ph in segs:
        piece = seqs[seqid][s-1:e]
        if strand == '-':
            piece = revcomp(piece)
        parts.append(piece)
    return ''.join(parts)

def translate(s):
    s = s.upper()
    aa = []
    for i in range(0, len(s) - 2, 3):
        aa.append(table.get(s[i:i+3], 'X'))
    return ''.join(aa)

stats = {'ok': 0, 'no_cds': 0, 'bad_start': 0, 'internal_stop': 0, 'frame': 0}
with open(cds_out, 'w') as cf, open(pep_out, 'w') as pf:
    for mid in mrnas:
        s = get_cds(mid)
        if s is None:
            stats['no_cds'] += 1
            continue
        s = s.upper()
        if len(s) % 3 != 0:
            stats['frame'] += 1
        aa = translate(s)
        if not s.startswith('ATG'):
            stats['bad_start'] += 1
        if '*' in aa[:-1]:
            stats['internal_stop'] += 1
        if s.startswith('ATG') and len(s) % 3 == 0:
            stats['ok'] += 1
        cf.write('>%s\n' % mid)
        for j in range(0, len(s), 60):
            cf.write(s[j:j+60] + '\n')
        pf.write('>%s\n' % mid)
        for j in range(0, len(aa), 60):
            pf.write(aa[j:j+60] + '\n')
print('stats', stats)
print('sizes', [(os.path.basename(p), os.path.getsize(p)) for p in (fa_out, gff3_out, gff5_out, cds_out, pep_out)])
