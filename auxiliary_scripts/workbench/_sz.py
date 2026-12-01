import csv,os
p=r"D:\lab-task\07_REPORTS\data_completeness_audit_20261123.tsv"
B=r"D:\lab-task\01_DATA_DOWNLOAD\data\downloads"
rows=list(csv.DictReader(open(p,encoding="utf-8-sig"),delimiter="\t"))
comp=[r for r in rows if r["status"]=="complete"]
print("complete:",len(comp))
def sz(r,role):
    f=r[role+"_file"]
    return os.path.getsize(os.path.join(B,r["dir"],f)) if f else 0
print("\n== complete 中 gff < 1MB 的 ==")
for r in comp:
    s=sz(r,"gff")
    if s < 1024*1024:
        print(f'{r["species_code"]}({r["showid"]}) gff={s/1024:.0f}KB cds={sz(r,"cds")/1e6:.1f}MB pep={sz(r,"pep")/1e6:.1f}MB {r["gff_file"]}')
print("\n== complete 中 cds 或 pep < 2MB 的 ==")
for r in comp:
    if sz(r,"cds") < 2*1024**2 or sz(r,"pep") < 2*1024**2:
        print(f'{r["species_code"]}({r["showid"]}) cds={sz(r,"cds")/1e6:.2f}MB pep={sz(r,"pep")/1e6:.2f}MB')
