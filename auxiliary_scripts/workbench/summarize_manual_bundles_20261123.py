# -*- coding: utf-8 -*-
"""Summarize manual_annotation bundles and their pairing status."""
import os, csv, re

BASE = r'D:\lab-task\01_DATA_DOWNLOAD\data\downloads'


def role(name):
    n = name.lower()
    if '.gff' in n:
        return 'gff'
    if 'cds' in n:
        return 'cds'
    if 'protein' in n or '.pep' in n or '.faa' in n:
        return 'pep'
    if re.search(r'\.(fa|fasta|fna)(\.gz)?$', n):
        return 'genome'
    return 'other'


def read_manifest(p):
    d = {}
    try:
        for line in open(p, encoding='utf-8', errors='ignore'):
            parts = line.rstrip('\n').split('\t')
            if len(parts) >= 2:
                d[parts[0].strip()] = parts[1].strip()
    except Exception:
        pass
    return d


def main():
    for d in sorted(os.listdir(BASE)):
        dp = os.path.join(BASE, d)
        m = os.path.join(dp, 'manual_annotation')
        if not os.path.isdir(m):
            continue
        files = [os.path.join(m, f) for f in os.listdir(m) if os.path.isfile(os.path.join(m, f))]
        roles = {}
        for p in files:
            roles.setdefault(role(os.path.basename(p)), []).append(os.path.basename(p))
        man = next((p for p in files if p.lower().endswith('manifest.tsv')), None)
        md = read_manifest(man) if man else {}
        flag = md.get('assembly_match', md.get('status', ''))
        overlap = md.get('pairing_overlap', md.get('seqid_overlap_with_current_genome', ''))
        print(f'{d}\tgenome={len(roles.get("genome", []))}\tgff={len(roles.get("gff", []))}\tcds={len(roles.get("cds", []))}\tpep={len(roles.get("pep", []))}\tassembly_match={flag}\toverlap={overlap}')


if __name__ == '__main__':
    main()
