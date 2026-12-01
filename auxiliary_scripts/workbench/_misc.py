import csv,os
p=r"D:\lab-task\07_REPORTS\data_completeness_audit_20261123.tsv"
rows=list(csv.DictReader(open(p,encoding="utf-8-sig"),delimiter="\t"))
comp=[r for r in rows if r["status"]=="complete"]
fs=[r for r in comp if "figshare" in r["gff_file"].lower()]
alt=[r for r in comp if "alt_annotation" in r["gff_file"].lower()]
print("complete:",len(comp))
print("  其中 figshare 注释:",len(fs),"  alt_annotation:",len(alt))
B=r"D:\lab-task\01_DATA_DOWNLOAD\data\downloads"
tot=0;n=0
for root,_,files in os.walk(B):
    for f in files:
        tot+=os.path.getsize(os.path.join(root,f));n+=1
print("DATA 文件数=%d 总体积=%.1f GB"%(n,tot/1024**3))
