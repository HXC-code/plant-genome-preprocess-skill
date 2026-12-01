import csv,os,gzip
p=r"D:\lab-task\07_REPORTS\data_completeness_audit_20261123.tsv"
B=r"D:\lab-task\01_DATA_DOWNLOAD\data\downloads"
rows=[r for r in csv.DictReader(open(p,encoding="utf-8-sig"),delimiter="\t") if r["status"]=="complete"]
def gheads(fp,limit=120):
    op=gzip.open if fp.lower().endswith(".gz") else open
    s=[]
    with op(fp,"rt",encoding="utf-8",errors="ignore") as f:
        for line in f:
            if line.startswith(">"):
                s.append(line[1:].split()[0])
                if len(s)>=limit: break
    return set(s)
def gffids(fp,limit=120):
    op=gzip.open if fp.lower().endswith(".gz") else open
    s=set();n=0
    with op(fp,"rt",encoding="utf-8",errors="ignore") as f:
        for line in f:
            if line.startswith("#") or not line.strip(): continue
            parts=line.split("\t")
            if len(parts)>=3:
                s.add(parts[0]);n+=1
                if n>=limit: break
    return s
bad=[]
for r in rows:
    gp=os.path.join(B,r["dir"],r["genome_file"]); fp=os.path.join(B,r["dir"],r["gff_file"])
    try:
        gh=gheads(gp); gi=gffids(fp)
        inter=gh & gi
        if not inter: bad.append((r["species_code"],r["showid"],list(gh)[:2],list(gi)[:2]))
    except Exception as e:
        bad.append((r["species_code"],r["showid"],"ERR",str(e)[:40]))
print("complete pairs checked:",len(rows),"no-overlap:",len(bad))
for x in bad: print(x)
