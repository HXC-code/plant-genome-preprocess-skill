import csv
p=r"D:\lab-task\01_DATA_DOWNLOAD\resources\download_inventory.tsv"
rows={r["showid"]:r for r in csv.DictReader(open(p,encoding="utf-8-sig"),delimiter="\t")}
for sid in ("137","3012","2989","143","5776","5617"):
    r=rows[sid]
    print(sid,r["species_code"],"| genome:",r["genome"],"| gff:",r["gff"],"| cds:",r["cds"],"| pep:",r["pep"])
