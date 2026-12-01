import gzip,os
B=r"D:\lab-task\01_DATA_DOWNLOAD\data\downloads"
cases=[
("6","6_Fabales_Fabaceae(Acacia confusa)","manual_annotation/6_Acacia_confusa.gff3.gz"),
("646","646_Fabales_Fabaceae(Biancaea sappan)","manual_annotation/646_Biancaea_sappan.gff3.gz"),
("1125","1125_Fabales_Fabaceae(Cercis canadensis)","manual_annotation/1125_Cercis_canadensis.gff3.gz"),
("1238","1238_Fabales_Fabaceae(Cicer bijugum)","normalized/s1238.transcript_only.normalized.gff.gz"),
("4200","4200_Fabales_Fabaceae(Phaseolus lunatus)","manual_annotation/4200_Phaseolus_lunatus.gff3"),
]
for sid,d,rel in cases:
    p=os.path.join(B,d,rel)
    print("###",sid,rel)
    try:
        op=gzip.open if p.lower().endswith(".gz") else open
        with op(p,"rt",encoding="utf-8",errors="ignore") as f:
            for i in range(10):
                line=f.readline()
                if not line: break
                print("  ",line.rstrip()[:200])
    except Exception as e: print("  ERR",e)
    print()
