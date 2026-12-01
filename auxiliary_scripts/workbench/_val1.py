import csv,os,re,gzip,time
B=r"D:\lab-task\01_DATA_DOWNLOAD\data\downloads"
P=r"D:\lab-task\07_REPORTS\annotation_validity_20261123.tsv"
rows=list(csv.DictReader(open(P,encoding="utf-8-sig"),delimiter="\t"))
print("== 状态分布明细（非 complete）==")
for r in rows:
    if r["status"]!="complete":
        print(f'{r["code"]}({r["showid"]})\t{r["status"]}\tgff_type={r["gff_type"]}\tgenome={r["genome"]}\tgff={r["gff"]}')
