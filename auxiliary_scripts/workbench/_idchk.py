import gzip,os
B=r"D:\lab-task\01_DATA_DOWNLOAD\data\downloads"
def head(p,n=6):
    op=gzip.open if p.lower().endswith(".gz") else open
    out=[]
    with op(p,"rt",encoding="utf-8",errors="ignore") as f:
        for line in f:
            if line.startswith(">"): out.append(line.split()[0][1:])
            elif line and not line.startswith("#"):
                out.append("SEQ:"+line.split("\t")[0])
            if len(out)>=n: break
    return out
cases={
 "137":("137_Fabales_Fabaceae(Albizia julibrissin)","GCA_037074505.1_ASM3707450v1_genomic.fna.gz","figshare_download/Albizia_julibrissin_scaffolds_v1_genes.gff.gz"),
 "2740":("2740_Fabales_Fabaceae(Leucaena leucocephala)","figshare_download/Leuceana_leucocephala_scaffolds_v1.fa.gz","figshare_download/Leucaena_leucocephala_scaffolds_v1_genes.gff.gz"),
 "5768":("5768_Fabales_Fabaceae(Vigna radiata)","alt_assembly/Vigna_radiata.genome.fa.gz","alt_annotation/GWHEUBS00000000.1.gff.gz"),
}
for k,(d,g,gf) in cases.items():
    gp=os.path.join(B,d,g); gfp=os.path.join(B,d,gf)
    print("###",k,"genome:",g)
    try: print("  genome heads:",head(gp,4))
    except Exception as e: print("  genome ERR",e)
    print("  gff seqids:",head(gfp,4))
