import gzip,os
B=r"D:\lab-task\01_DATA_DOWNLOAD\data\downloads"
files=[
("137","137_Fabales_Fabaceae(Albizia julibrissin)","figshare_download/Albizia_julibrissin_scaffolds_v1_genes.gff.gz"),
("2740","2740_Fabales_Fabaceae(Leucaena leucocephala)","figshare_download/Leucaena_leucocephala_scaffolds_v1_genes.gff.gz"),
("3012","3012_Fabales_Fabaceae(Melilotus officinalis)","figshare_download/CMX.repeat.gff"),
("5752","5752_Fabales_Fabaceae(Vicia sativa ssp. amphicarpa)","figshare_download/Vsam.gff"),
("5768","5768_Fabales_Fabaceae(Vigna radiata)","alt_annotation/GWHEUBS00000000.1.gff.gz"),
("125","125_Fabales_Fabaceae(Aeschynomene evenia)","alt_annotation/Aeschynomene_evenia.gff.gz"),
]
for sid,d,rel in files:
    p=os.path.join(B,d,rel)
    print("###",sid,rel)
    try:
        op=gzip.open if p.lower().endswith(".gz") else open
        with op(p,"rt",encoding="utf-8",errors="ignore") as f:
            for i in range(8):
                line=f.readline()
                if not line: break
                print("  ",line.rstrip()[:180])
    except Exception as e:
        print("  ERR",e)
    print()
