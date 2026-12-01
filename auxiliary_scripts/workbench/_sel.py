import csv,os
p=r"D:\lab-task\07_REPORTS\data_completeness_audit_20261123.tsv"
rows=list(csv.DictReader(open(p,encoding="utf-8-sig"),delimiter="\t"))
ids=["137","3012","4449","4309","2740","5752","193","4577","5768","2989","3067","5692"]
for r in rows:
    if r["showid"] in ids:
        print(f'--- {r["species_code"]}({r["showid"]}) {r["Species"]} status={r["status"]} dir={r["dir"]}')
        for role in ("genome","gff","cds","pep"):
            print(f'   {role}: {r[role]} n={r["n_"+role]} -> {r[role+"_file"]}')
        print("   missing:",r["missing_core"])
