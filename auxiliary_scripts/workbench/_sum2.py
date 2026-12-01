import csv,os
p=r"D:\lab-task\07_REPORTS\data_completeness_audit_20261123.tsv"
rows=list(csv.DictReader(open(p,encoding="utf-8-sig"),delimiter="\t"))
from collections import Counter
miss=Counter(); 
for r in rows:
    for m in r["missing_core"].split("|"):
        if m: miss[m]+=1
print("缺项计数(207):",dict(miss))
print("\n== genome_only 但目录里其实有注释文件(内容无效) ==")
for r in rows:
    if r["status"]=="genome_only" and (int(r["n_gff"])+int(r["n_cds"])+int(r["n_pep"]))>0:
        print(f'{r["species_code"]}({r["showid"]}) {r["Species"]} n_gff={r["n_gff"]} n_cds={r["n_cds"]} n_pep={r["n_pep"]}')
print("\n== no_directory 物种名 ==")
print("; ".join(f'{r["species_code"]}({r["showid"]}) {r["Species"]}' for r in rows if r["status"]=="no_directory"))
print("\n== annotation_only 明细 ==")
for r in rows:
    if r["status"].startswith("annotation_only"):
        print(f'{r["species_code"]}({r["showid"]}) {r["Species"]} gff={os.path.basename(r["gff_file"])} cds={os.path.basename(r["cds_file"])} pep={os.path.basename(r["pep_file"])}')
print("\n== organelle/junk 明细 ==")
for r in rows:
    if r["status"]=="organelle_or_junk_only":
        print(f'{r["species_code"]}({r["showid"]}) {r["Species"]}')
