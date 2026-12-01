# -*- coding: utf-8 -*-
import gzip, os, re, sys

d = r'D:\lab-task\01_DATA_DOWNLOAD\data\downloads\5905_Alismatales_Araceae(Zantedeschia elliottiana)'
fa_in = os.path.join(d, 'JARZZO01.fasta.gz')
gff_in = os.path.join(d, 'manual_annotation', '5905_Zantedeschia_elliottiana.gff3.gz')
prefix = 'Zantedeschia_elliottiana'
fa_out = os.path.join(d, prefix + '.genome.fasta')
gff5 = os.path.join(d, prefix + '.simple5.gff')
cds_out = os.path.join(d, prefix + '.cds.fa')
pep_out = os.path.join(d, prefix + '.pep.fa')

recs = []; name=None; buf=[]
with gzip.open(fa_in, 'rt') as f:
    for line in f:
        line=line.rstrip('\n')
        if line.startswith('>'):
            if name is not None: recs.append((name, ''.join(buf)))
            name=line[1:].strip(); buf=[]
        else: buf.append(line.strip())
if name is not None: recs.append((name, ''.join(buf)))

def target(h):
    m = re.search(r'(Chr\d+|Ctg\d+)', h)
    return m.group(1) if m else None
seqs = {}
for h,s in recs:
    t = target(h)
    if t: seqs[t] = s.upper()
print('genome seqs',len(recs),'named',len(seqs),'bp',sum(len(x) for x in seqs.values()))

mrnas={}; cds={}; genes=0
with gzip.open(gff_in,'rt') as f:
    for line in f:
        if line.startswith('#') or not line.strip(): continue
        p=line.rstrip('\n').split('\t')
        if len(p)<9: continue
        seqid,src,typ,start,end,score,strand,phase,attrs=p
        a=dict(kv.split('=',1) for kv in attrs.split(';') if '=' in kv)
        if typ=='gene': genes+=1
        elif typ=='mRNA': mrnas[a['ID']]=(seqid,int(start),int(end),strand)
        elif typ=='CDS': cds.setdefault(a['Parent'],[]).append((int(start),int(end),int(phase)))
print('genes',genes,'mRNAs',len(mrnas),'CDS parents',len(cds))
missing=set(mrnas[i][0] for i in mrnas)-set(seqs)
print('GFF seqids',len(set(mrnas[i][0] for i in mrnas)),'missing',len(missing),list(missing)[:10])

order=sorted(seqs, key=lambda x:(0,int(x[3:])) if x.startswith('Chr') else (1,int(x[3:]) if x[3:].isdigit() else 999999,x))
with open(fa_out,'w') as o:
    for nm in order:
        s=seqs[nm]; o.write('>'+nm+'\n')
        for j in range(0,len(s),60): o.write(s[j:j+60]+'\n')
with open(gff5,'w') as o:
    for mid,(seqid,s,e,strand) in mrnas.items(): o.write('%s\t%d\t%d\t%s\t%s\n'%(seqid,s,e,strand,mid))

comp=str.maketrans('ACGTN','TGCAN')
table={'TTT':'F','TTC':'F','TTA':'L','TTG':'L','CTT':'L','CTC':'L','CTA':'L','CTG':'L','ATT':'I','ATC':'I','ATA':'I','ATG':'M','GTT':'V','GTC':'V','GTA':'V','GTG':'V','TCT':'S','TCC':'S','TCA':'S','TCG':'S','CCT':'P','CCC':'P','CCA':'P','CCG':'P','ACT':'T','ACC':'T','ACA':'T','ACG':'T','GCT':'A','GCC':'A','GCA':'A','GCG':'A','TAT':'Y','TAC':'Y','TAA':'*','TAG':'*','CAT':'H','CAC':'H','CAA':'Q','CAG':'Q','AAT':'N','AAC':'N','AAA':'K','AAG':'K','GAT':'D','GAC':'D','GAA':'E','GAG':'E','TGT':'C','TGC':'C','TGA':'*','TGG':'W','CGT':'R','CGC':'R','CGA':'R','CGG':'R','AGT':'S','AGC':'S','AGA':'R','AGG':'R','GGT':'G','GGC':'G','GGA':'G','GGG':'G'}
def rc(s): return s.translate(comp)[::-1]
def get_cds(mid):
    segs=cds.get(mid,[])
    if not segs: return None
    seqid,ms,me,strand=mrnas[mid]
    segs.sort()
    if strand=='-': segs=segs[::-1]
    parts=[]
    for i,(s,e,ph) in enumerate(segs):
        piece=seqs[seqid][s-1:e]
        if strand=='-': piece=rc(piece)
        if i==0 and ph: piece=piece[ph:]
        parts.append(piece)
    return ''.join(parts)

stats={'ok':0,'no_cds':0,'bad_start':0,'internal_stop':0,'frame':0}
with open(cds_out,'w') as cf, open(pep_out,'w') as pf:
    for mid in mrnas:
        s=get_cds(mid)
        if s is None: stats['no_cds']+=1; continue
        s=s.upper(); aa=''.join(table.get(s[i:i+3],'X') for i in range(0,len(s)-2,3))
        if not s.startswith('ATG'): stats['bad_start']+=1
        if len(s)%3: stats['frame']+=1
        if '*' in aa[:-1]: stats['internal_stop']+=1
        if s.startswith('ATG') and len(s)%3==0: stats['ok']+=1
        cf.write('>%s\n'%mid)
        for j in range(0,len(s),60): cf.write(s[j:j+60]+'\n')
        pf.write('>%s\n'%mid)
        for j in range(0,len(aa),60): pf.write(aa[j:j+60]+'\n')
print('stats',stats)
print('sizes',[(os.path.basename(p),os.path.getsize(p)) for p in (fa_out,gff5,cds_out,pep_out)])
