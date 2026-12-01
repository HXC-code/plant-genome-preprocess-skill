# -*- coding: utf-8 -*-
import os, re, collections

d = r'D:\lab-task\01_DATA_DOWNLOAD\data\downloads\485_Piperales_Aristolochiaceae(Aristolochia contorta)'
fa_in = os.path.join(d, 'ncbi_dataset', 'data', 'GCA_022405105.1', 'GCA_022405105.1_ASM2240510v1_genomic.fna')
fa_out = os.path.join(d, 'Aristolochia_contorta.genome.fasta')
gff5 = os.path.join(d, 'Aristolochia_contorta.simple5.gff')
cds_in = os.path.join(d, 'Arico.cds')
pep_in = os.path.join(d, 'Arico.pep')
cds_out = os.path.join(d, 'Aristolochia_contorta.cds.fa')
pep_out = os.path.join(d, 'Aristolochia_contorta.pep.fa')

recs = []
name = None
buf = []
for line in open(fa_in):
    line = line.rstrip('\n')
    if line.startswith('>'):
        if name is not None:
            recs.append((name, ''.join(buf)))
        name = line[1:].strip()
        buf = []
    else:
        buf.append(line.strip())
if name is not None:
    recs.append((name, ''.join(buf)))

def norm(desc):
    m = re.search(r'linkage group (LG\d+)', desc)
    if m:
        return m.group(1)
    m = re.search(r'(Contig\S+)', desc)
    if m:
        return m.group(1).rstrip(',')
    return desc.split()[0]

mapped = {}
for h, s in recs:
    desc = h.split(' ', 1)[1] if ' ' in h else ''
    mapped[norm(desc)] = (h.split()[0], s)
print('records', len(recs), 'mapped', len(mapped))

seqids = set(l.split('\t')[0] for l in open(gff5))
print('gff seqids', len(seqids), 'missing', len(seqids - set(mapped)))

with open(fa_out, 'w') as o:
    for nm in sorted(mapped, key=lambda x: (x.startswith('Contig'), x)):
        if nm not in seqids:
            continue
        s = mapped[nm][1]
        o.write('>' + nm + '\n')
        for j in range(0, len(s), 60):
            o.write(s[j:j+60] + '\n')
print('genome written', os.path.getsize(fa_out), 'bp', sum(len(mapped[n][1]) for n in mapped if n in seqids))

# annotation ID consistency
bed_ids = [l.split('\t')[1] for l in open(os.path.join(d, 'Arico.bed')) if l.strip()]
cds_ids = [l[1:].strip() for l in open(cds_in) if l.startswith('>')]
pep_ids = [l[1:].strip() for l in open(pep_in) if l.startswith('>')]
print('ids', len(bed_ids), len(cds_ids), len(pep_ids), 'bed==cds', set(bed_ids) == set(cds_ids), 'bed==pep', set(bed_ids) == set(pep_ids))
print('unique bed', len(set(bed_ids)))

for src, dst in ((cds_in, cds_out), (pep_in, pep_out)):
    with open(src) as f, open(dst, 'w') as o:
        o.write(f.read())
print('copied', os.path.getsize(cds_out), os.path.getsize(pep_out))
