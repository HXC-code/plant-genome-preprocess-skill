# -*- coding: utf-8 -*-
import os, re, json, gzip
from collections import Counter

BASE = r'D:\lab-task\01_DATA_DOWNLOAD\data\downloads'
SPECIES = {
 '2578': 'Inga_oerstediana',
 '2986': 'Medicago_arabica',
 '5617': 'Trifolium_occidentale',
 '2989': 'Medicago_lupulina',
}
CODON = {
 'TTT':'F','TTC':'F','TTA':'L','TTG':'L','TCT':'S','TCC':'S','TCA':'S','TCG':'S',
 'TAT':'Y','TAC':'Y','TAA':'*','TAG':'*','TGT':'C','TGC':'C','TGA':'*','TGG':'W',
 'CTT':'L','CTC':'L','CTA':'L','CTG':'L','CCT':'P','CCC':'P','CCA':'P','CCG':'P',
 'CAT':'H','CAC':'H','CAA':'Q','CAG':'Q','CGT':'R','CGC':'R','CGA':'R','CGG':'R',
 'ATT':'I','ATC':'I','ATA':'I','ATG':'M','ACT':'T','ACC':'T','ACA':'T','ACG':'T',
 'AAT':'N','AAC':'N','AAA':'K','AAG':'K','AGT':'S','AGC':'S','AGA':'R','AGG':'R',
 'GTT':'V','GTC':'V','GTA':'V','GTG':'V','GCT':'A','GCC':'A','GCA':'A','GCG':'A',
 'GAT':'D','GAC':'D','GAA':'E','GAG':'E','GGT':'G','GGC':'G','GGA':'G','GGG':'G',
}
def trans(s):
 s=s.upper(); return ''.join(CODON.get(s[i:i+3],'X') for i in range(0,len(s)-2,3))
def readfa(p):
 d={}; n=None; b=[]
 with open(p,encoding='utf-8') as f:
  for l in f:
   if l.startswith('>'):
    if n: d[n]=''.join(b)
    n=l[1:].split()[0]; b=[]
   else: b.append(l.strip())
  if n: d[n]=''.join(b)
 return d
def find(sid):
 for d in os.listdir(BASE):
  if d.startswith(sid+'_'): return os.path.join(BASE,d)
res={}
for sid,sp in SPECIES.items():
 d=find(sid)
 g=readfa(os.path.join(d,sp+'.genome.fasta'))
 simple=[l.rstrip('\n').split('\t') for l in open(os.path.join(d,sp+'.simple5.gff'),encoding='utf-8') if l.strip()]
 cds=readfa(os.path.join(d,sp+'.cds.fa'))
 pep=readfa(os.path.join(d,sp+'.pep.fa'))
 ids=[x[4] for x in simple]
 seqids=set(x[0] for x in simple)
 print('\n###',sid,sp)
 print('genome seqs',len(g),'bp',sum(len(x) for x in g.values()))
 print('simple5',len(simple),'unique ids',len(set(ids)),'seqids',len(seqids),'missing in genome',seqids-set(g))
 print('cds',len(cds),'pep',len(pep),'id sets equal',set(ids)==set(cds)==set(pep))
 print('gene models',len(set(re.sub(r'\.t\d+$','',i) for i in ids)))
 # sequence checks
 atg=nonatg=frame=internal=0; exact=0; mismatch=0; xaa=0
 for i in ids:
  s=cds[i]; p=pep[i].rstrip('*')
  if len(s)%3: frame+=1
  if p.startswith('M'): atg+=1
  elif p: nonatg+=1
  if '*' in p[:-1]: internal+=1
  tr=trans(s).rstrip('*')
  if tr==p: exact+=1
  else: mismatch+=1
  if 'X' in p: xaa+=1
 print('startM',atg,'startNonM',nonatg,'frame_not3',frame,'internal_stop',internal,'pep_has_X',xaa,'cds_translate_eq_pep',exact,'mismatch',mismatch)
 print('sizes', {f:os.path.getsize(os.path.join(d,f)) for f in [sp+'.genome.fasta',sp+'.simple5.gff',sp+'.cds.fa',sp+'.pep.fa']})
 res[sid]=dict(species=sp,genome_seqs=len(g),genome_bp=sum(len(x) for x in g.values()),simple5=len(simple),ids=len(set(ids)),seqids_simple5=len(seqids),cds=len(cds),pep=len(pep),gene_models=len(set(re.sub(r'\.t\d+$','',i) for i in ids)),startM=atg,startNonM=nonatg,frame_not3=frame,internal_stop=internal,pep_X=xaa,exact=exact,mismatch=mismatch)
json.dump(res,open(r'D:\lab-task\90_WORKBENCH\ensembl_4_validation.json','w',encoding='utf-8'),ensure_ascii=False,indent=1)
print('\nDONE')
