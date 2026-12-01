# -*- coding: utf-8 -*-
"""Build WGDI four-file bundles from Ensembl GFF3 + official PEP + unmasked genome."""
import os, re, gzip, json, sys, time
from collections import defaultdict

BASE = r'D:\lab-task\01_DATA_DOWNLOAD\data\downloads'
SPECIES = {
    '2578': ('Inga_oerstediana', 'Inga oerstediana'),
    '2986': ('Medicago_arabica', 'Medicago arabica'),
    '5617': ('Trifolium_occidentale', 'Trifolium occidentale'),
    '2989': ('Medicago_lupulina', 'Medicago lupulina'),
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
COMP = str.maketrans('ACGTNacgtn', 'TGCANtgcan')

def revcomp(s):
    return s.translate(COMP)[::-1]

def translate(s):
    s = s.upper()
    return ''.join(CODON.get(s[i:i+3], 'X') for i in range(0, len(s)-2, 3))

def attr(s):
    d = {}
    for kv in s.strip().split(';'):
        if '=' in kv:
            k, v = kv.split('=', 1)
            d[k] = v
    return d

def clean_id(v):
    for p in ('transcript:', 'gene:', 'CDS:'):
        if v.startswith(p):
            return v[len(p):]
    return v

def versionless(v):
    return re.sub(r'\.\d+$', '', v)

def natkey(s):
    return [int(t) if t.isdigit() else t.lower() for t in re.split(r'(\d+)', s)]

def find_dir(sid):
    for d in os.listdir(BASE):
        if d.startswith(sid + '_'):
            return os.path.join(BASE, d)
    raise RuntimeError('dir not found ' + sid)

def load_pep(path):
    m = {}
    with gzip.open(path, 'rt', encoding='utf-8', errors='replace') as f:
        name = None; seq = []
        for line in f:
            if line.startswith('>'):
                if name is not None: m[name] = ''.join(seq)
                h = line[1:].strip()
                name = h.split()[0]
                mt = re.search(r'transcript:(\S+)', h)
                if mt: name = versionless(mt.group(1))
                seq = []
            else:
                seq.append(line.strip())
        if name is not None: m[name] = ''.join(seq)
    return m

def read_gff(path):
    mrna = {}   # tid -> dict
    genes = {}
    cds = defaultdict(list)
    seqids = set()
    with gzip.open(path, 'rt', encoding='utf-8', errors='replace') as f:
        for line in f:
            if line.startswith('#'): continue
            a = line.rstrip('\n').split('\t')
            if len(a) < 9: continue
            seqid, _, typ, start, end, _, strand, phase, at = a
            seqids.add(seqid)
            d = attr(at)
            if typ == 'gene':
                gid = clean_id(d.get('ID', ''))
                if gid: genes[gid] = {'seqid': seqid, 'start': int(start), 'end': int(end), 'strand': strand}
            elif typ == 'mRNA':
                tid = clean_id(d.get('ID', ''))
                gid = clean_id(d.get('Parent', ''))
                if not tid: continue
                mrna[tid] = {'seqid': seqid, 'start': int(start), 'end': int(end),
                             'strand': strand, 'gene': gid,
                             'biotype': d.get('biotype', '')}
            elif typ == 'CDS':
                par = clean_id(d.get('Parent', ''))
                for p in par.split(','):
                    cds[p].append((int(start), int(end), strand, int(phase)))
    return mrna, genes, cds, seqids

def write_genome(src, dst):
    n = 0; bp = 0
    with gzip.open(src, 'rt', encoding='utf-8', errors='replace') as fi, open(dst, 'w', encoding='utf-8') as fo:
        name = None
        for line in fi:
            if line.startswith('>'):
                name = line[1:].split()[0]
                fo.write('>' + name + '\n')
                n += 1
            else:
                s = line.strip()
                if s:
                    fo.write(s + '\n')
                    bp += len(s)
    return n, bp

def main():
    global SPECIES
    if len(sys.argv) > 1:
        SPECIES = {k:v for k,v in SPECIES.items() if k in sys.argv[1:]}
    stats_all = {}
    for sid, (canon, label) in SPECIES.items():
        d = find_dir(sid)
        tgff = os.path.join(d, 'ensembl_genes.gff3.gz')
        tpep = os.path.join(d, 'ensembl_pep.fa.bgz')
        tgen = os.path.join(d, 'ensembl_unmasked.fa.bgz')
        for p in (tgff, tpep, tgen):
            if not os.path.exists(p): raise RuntimeError('missing ' + p)
        t0 = time.time()
        print('\n###', sid, canon, flush=True)
        genome_out = os.path.join(d, canon + '.genome.fasta')
        nseq, nbp = write_genome(tgen, genome_out)
        print('genome', nseq, nbp, flush=True)
        mrna, genes, cds, gff_seqids = read_gff(tgff)
        pep = load_pep(tpep)
        print('gff seqids', len(gff_seqids), 'mRNA', len(mrna), 'genes', len(genes), 'pep', len(pep), flush=True)

        # protein-coding mRNA only, with CDS and official peptide
        prot = {tid: r for tid, r in mrna.items()
                if r.get('biotype') == 'protein_coding' and tid in cds}
        have_pep = [t for t in prot if t in pep]
        print('protein_coding mRNA', len(prot), 'with official pep', len(have_pep), flush=True)

        # order: seqid natural, gene start, transcript id
        ordered = sorted(prot.items(), key=lambda kv: (natkey(kv[1]['seqid']), kv[1]['start'], kv[1]['end'], kv[0]))
        gene_order = []
        for tid, r in ordered:
            if r['gene'] not in gene_order:
                gene_order.append(r['gene'])
        gene_num = {g: i+1 for i, g in enumerate(gene_order)}
        tx_num = defaultdict(int)
        newname = {}
        simple_lines = []
        for tid, r in ordered:
            g = r['gene']; tx_num[g] += 1
            nn = 'g%d.t%d' % (gene_num[g], tx_num[g])
            newname[tid] = nn
            simple_lines.append((r['seqid'], r['start'], r['end'], r['strand'], nn, tid, r['gene']))

        # CDS
        cds_out = os.path.join(d, canon + '.cds.fa')
        pep_out = os.path.join(d, canon + '.pep.fa')
        simple_out = os.path.join(d, canon + '.simple5.gff')
        seq_cache = {}
        def getseq(seqid):
            if seqid in seq_cache: return seq_cache[seqid]
            seq = []; on = False
            with open(genome_out, encoding='utf-8') as f:
                for line in f:
                    if line.startswith('>'):
                        if on: break
                        on = (line[1:].split()[0] == seqid)
                    elif on:
                        seq.append(line.strip())
            s = ''.join(seq).upper()
            seq_cache[seqid] = s
            return s

        exact = 0; mismatch = 0; no_pep = 0; atg = 0; nonatg = 0; frame = 0; internal = 0; written = 0
        with open(cds_out, 'w', encoding='utf-8') as fc, open(pep_out, 'w', encoding='utf-8') as fp:
            for seqid, start, end, strand, nn, tid, gid in simple_lines:
                segs = sorted(cds[tid], key=lambda x: x[0], reverse=(strand == '-'))
                chrom = getseq(seqid)
                if not chrom: continue
                pieces = []
                for s, e, st, ph in segs:
                    sub = chrom[s-1:e]
                    if st == '-': sub = revcomp(sub)
                    pieces.append(sub)
                cdsseq = ''.join(pieces)
                if len(cdsseq) % 3 != 0: frame += 1
                protseq = translate(cdsseq)
                if protseq.startswith('M'): atg += 1
                else: nonatg += 1
                if '*' in protseq[:-1]: internal += 1
                fc.write('>' + nn + '\n')
                for i in range(0, len(cdsseq), 60): fc.write(cdsseq[i:i+60] + '\n')
                if tid in pep:
                    p = pep[tid].rstrip('*')
                    source = 'official'
                    if protseq.rstrip('*') == p: exact += 1
                    else: mismatch += 1
                else:
                    p = protseq.rstrip('*')
                    source = 'derived_from_CDS'
                    no_pep += 1
                fp.write('>' + nn + '\n')
                for i in range(0, len(p), 60): fp.write(p[i:i+60] + '\n')
                written += 1
        with open(simple_out, 'w', encoding='utf-8') as fs:
            for seqid, start, end, strand, nn, tid, gid in simple_lines:
                fs.write('%s\t%d\t%d\t%s\t%s\n' % (seqid, start, end, strand, nn))

        # health checks
        gff_set = set(gff_seqids)
        gff_present = 0
        genome_headers = set()
        with open(genome_out, encoding='utf-8') as f:
            for line in f:
                if line.startswith('>'): genome_headers.add(line[1:].split()[0])
        simple_seqids = set(x[0] for x in simple_lines)
        missing = sorted(simple_seqids - genome_headers)
        stat = {'species': canon, 'sid': sid, 'gff_seqids': len(gff_set), 'genome_seqs': len(genome_headers),
                'genome_bp': nbp, 'genes_total': len(genes), 'mrna_total': len(mrna),
                'protein_coding': len(prot), 'with_pep': len(have_pep), 'written': written,
                'seqids_in_simple5': len(simple_seqids), 'missing_genome_seqids': missing[:10],
                'cds_exact_match_pep': exact, 'cds_mismatch_pep': mismatch, 'no_pep': no_pep,
                'start_ATG': atg, 'start_nonATG': nonatg, 'frame_not_multiple3': frame,
                'internal_stop': internal, 'seconds': round(time.time()-t0,1),
                'sizes': {os.path.basename(p): os.path.getsize(p) for p in [genome_out, simple_out, cds_out, pep_out]}}
        print(json.dumps(stat, ensure_ascii=False, indent=1), flush=True)
        stats_all[sid] = stat
    stats_path = r'D:\lab-task\90_WORKBENCH\ensembl_4_stats.json'
    old = {}
    if os.path.exists(stats_path):
        old = json.load(open(stats_path, encoding='utf-8'))
    old.update(stats_all)
    with open(stats_path,'w',encoding='utf-8') as f:
        json.dump(old, f, ensure_ascii=False, indent=1)
    print('ALL DONE')

if __name__ == '__main__':
    main()
