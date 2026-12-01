# -*- coding: utf-8 -*-
"""Check Ormosia GFF/CDS/PEP ID consistency before the genome arrives."""
import gzip
import re
from collections import Counter

GFF = r"D:\lab-task\work\dl\ohen\EVM.final.gene.gff3"
CDS = r"D:\lab-task\work\dl\ohen\EVM.final.gene.cds.fa"
PEP = r"D:\lab-task\work\dl\ohen\EVM.final.gene.pep.fa"


def read_ids(path):
    ids = set()
    opener = gzip.open if path.endswith(".gz") else open
    with opener(path, "rt", errors="replace") as handle:
        for line in handle:
            if line.startswith(">"):
                ids.add(line[1:].strip().split()[0])
    return ids


def gff_ids(path):
    genes = set()
    mrnas = set()
    types = Counter()
    with open(path, "r", errors="replace") as handle:
        for line in handle:
            if line.startswith("#"):
                continue
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 9:
                continue
            types[parts[2]] += 1
            if parts[2].lower() in ("gene", "mrna"):
                ident = re.search(r"ID=([^;]+)", parts[8])
                if ident:
                    (genes if parts[2].lower() == "gene" else mrnas).add(ident.group(1))
    return genes, mrnas, types


def main():
    genes, mrnas, types = gff_ids(GFF)
    cds = read_ids(CDS)
    pep = read_ids(PEP)
    print("GFF: genes %d mrnas %d rows %d" % (len(genes), len(mrnas), sum(types.values())))
    print("  types:", types.most_common(6))
    print("CDS records:", len(cds))
    print("PEP records:", len(pep))
    print("CDS == PEP ids:", cds == pep)
    print("CDS - mrnas:", len(cds - mrnas), " mrnas - CDS:", len(mrnas - cds))
    print("  example cds id:", sorted(cds)[0] if cds else None)
    print("  example mrna id:", sorted(mrnas)[0] if mrnas else None)
    print("  example pep id:", sorted(pep)[0] if pep else None)


if __name__ == "__main__":
    main()
