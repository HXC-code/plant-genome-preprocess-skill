import csv
p=r"D:\lab-task\07_REPORTS\data_completeness_audit_20261123.tsv"
rows=list(csv.DictReader(open(p,encoding="utf-8-sig"),delimiter="\t"))
print("== 每类明细（非 complete）==")
for r in rows:
    if r["status"]!="complete":
        print(f'{r["code"]}({r["showid"]})\t{r["status"]}\tmissing={r["missing"]}\tnotes={r["notes"]}')
print("\n== complete 中带备注的 ==")
for r in rows:
    if r["status"]=="complete" and r["notes"]:
        print(f'{r["code"]}({r["showid"]})\tnotes={r["notes"]}')
from collections import Counter
miss=Counter()
for r in rows:
    for m in r["missing"].split("|"):
        if m: miss[m]+=1
print("\n== 缺项计数 ==",dict(miss))
