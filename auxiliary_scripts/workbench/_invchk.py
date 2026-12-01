import csv,os
INV=r"D:\lab-task\01_DATA_DOWNLOAD\resources\download_inventory.tsv"
rows=list(csv.DictReader(open(INV,encoding="utf-8-sig"),delimiter="\t"))
aff=["137","143","2989","3012","3067","4029","4300","4353","4577","4579","4580","4","5363","5617","5692","5776"]
for r in rows:
    if r["showid"] in aff:
        print("###",r["showid"],r["species_code"],r["Species"])
        for c in ("genome","gff","cds","pep","rna","gbff","gtf"):
            print("   ",c,"=",r[c])
