import csv
p=r"D:\lab-task\07_REPORTS\annotation_validity_20261123.tsv"
rows=list(csv.DictReader(open(p,encoding="utf-8-sig"),delimiter="\t"))
for code in ("Amm","Vum","Ohe","Bpr","Ana","Mof","Pst","Ses"):
    for r in rows:
        if r["code"]==code:
            print(code,r["showid"],r["status"],"| genome:",r["genome"],"| gff:",r["gff"],"| ",r["gff_type"])
