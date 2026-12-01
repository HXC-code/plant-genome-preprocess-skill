# -*- coding: utf-8 -*-
"""Build the pilot-20 annotation-gap verdict table."""
import csv
import os

JOB_TABLE = r"D:\lab-task\01_DATA_DOWNLOAD\resources\current_gap_jobs.tsv"
OUT_TSV = r"D:\lab-task\01_DATA_DOWNLOAD\resources\annotation_gap_pilot20_20261123.tsv"

# rank, show_id, source, detail, access, verdict, next_action
PILOT = {
    "191": dict(
        grade="A",
        source="Zenodo 22992204 (Plant Commun. 2024, doi:10.1016/j.xplc.2024.100891)",
        detail="genome(AMO_genome_v1.0.fasta.gz 240MB) + gff3(42.7MB) + cds(22.9MB) + proteins(14.4MB) 四件套",
        access="本机可下（Zenodo 直连，实测 0.13-0.4MB/s）",
        verdict="可补全",
        action="下完后做 seqid/CDS-PEP 一致性校验，GFF 能对上现有 GWHERPV 基因组则直接安装，否则补下 genome 做整包",
    ),
    "2718": dict(
        grade="A",
        source="Zenodo 20684443 (Chromosome-scale genomes of duckweeds)",
        detail="Lemna_minuta_assembly.fasta(315MB) + gff3(66.8MB) + CDS(27.7MB) + Protein(9.4MB) 四件套",
        access="本机可下（Zenodo 直连）",
        verdict="可补全",
        action="下完校验；本地现有组装是 GCA_024174645.1(Salk)，若 seqid 不同则用 Zenodo 自带的 assembly 做整包",
    ),
    "5361": dict(
        grade="A",
        source="Zenodo 7750935 (Sophora flavescens genome)",
        detail="Sfla_v1.chromosomes.fa(2.1GB) + cdna.gff3(71MB) + proteins.fa(26MB) + transcripts.fa(79MB)；无现成 CDS",
        access="本机可下（Zenodo 直连）",
        verdict="可补（CDS 需派生）",
        action="先只下 gff3+proteins（约 100MB），GFF 对上 GCA_030762895.1 就用本地基因组提取 CDS；2.1GB 的 genome 非必要",
    ),
    "3304": dict(
        grade="B+",
        source="Figshare 28530701（已在本地）+ Zenodo 18093271 / 18417028",
        detail="本地 manual_annotation 已有 gff3/cds/pep（180,038 基因），但属另一套 scaffold 组装，seqid 重叠 0%；Zenodo 有配套注释/基因组包",
        access="Figshare 403；Zenodo 可下（01.Annotation.zip 1.33GB 或 05.ANO.zip 258MB）",
        verdict="有条件可补（缺同款基因组）",
        action="从 Zenodo 取 05.ANO.zip 里的基因组，与本地注释配对；配对成功即整包入库",
    ),
    "198": dict(
        grade="C+",
        source="Figshare 10.6084/m9.figshare.15169578",
        detail="同 DOI 含 A. albus 与 A. konjac 基因组+注释（Front. Plant Sci. 2025，GCA_047678385.1，5.94Gb）",
        access="本机 figshare.com/ndownloader 全 403（疑似地域封锁），浏览器通道亦超时",
        verdict="有源不可下",
        action="换网络（校园网/代理/VM）或让有外网的同学代下；文件按 DOI 直取即可",
    ),
    "5905": dict(
        grade="C+",
        source="Figshare 10.6084/m9.figshare.22656112",
        detail="Zantedeschia elliottiana genomic + annotation 打包",
        access="同上，figshare 403",
        verdict="有源不可下",
        action="同 198，换出口 IP 后直下",
    ),
    "5364": dict(
        grade="C+",
        source="BMC Genomics 2023 (PMC10464357) Supplementary file 1",
        detail="12864_2023_9516_MOESM1_ESM.zip，内含 GFF",
        access="PMC / Springer / EuropePMC 附件全 403",
        verdict="有源不可下",
        action="换出口 IP；或走 PMC OA 批量接口(OAI)拿包",
    ),
    "485": dict(
        grade="B-",
        source="CoGe（论文 Data availability 指明）",
        detail="Aristolochia contorta 注释在线可浏览（genomevolution.org 站点 200）",
        access="站点可达，但 API genomes/search 恒报 Search term 太短，导出流程未打通",
        verdict="可补（需打通导出）",
        action="用浏览器登录 CoGe 网页版，在 GenomeList 里按物种过滤后走 Export→GFF 手工导出",
    ),
    "5976": dict(
        grade="B-",
        source="Science Data Bank doi:10.57760/sciencedb.0782875（基因组 10.57760/sciencedb.1093174）",
        detail="2025 Sci Data 论文配套注释",
        access="scidb.cn 首页 200，但 DOI 解析 404、OAI idDoesNotExist、检索页 404",
        verdict="可补（需定位数据集页）",
        action="在 scidb.cn 站内用中文/拉丁名检索，或邮件问通讯作者要 DOI 直链",
    ),
    "137": dict(
        grade="D",
        source="无",
        detail="NCBI 有组装（PRJNA1005079）但无 GFF；GWH、Zenodo、Dryad、Ensembl Plants 均无",
        access="—",
        verdict="不可补（公共渠道无注释）",
        action="转入自注释队列（BRAKER3 + 同物种 RNA-seq）或联系作者",
    ),
    "4563": dict(
        grade="D",
        source="无",
        detail="Hongmu 项目（Sci Data 2023, PMID 37848504）只沉积组装，无注释",
        access="—",
        verdict="不可补（公共渠道无注释）",
        action="转自注释队列",
    ),
    "4562": dict(
        grade="D",
        source="无",
        detail="同 4563，仅组装",
        access="—",
        verdict="不可补（公共渠道无注释）",
        action="转自注释队列",
    ),
    "4956": dict(
        grade="D",
        source="无",
        detail="同 Hongmu 项目，仅组装",
        access="—",
        verdict="不可补（公共渠道无注释）",
        action="转自注释队列",
    ),
    "143": dict(
        grade="D",
        source="无（DToL 承诺待出）",
        detail="Wellcome Open Res 2025 论文称将经 Ensembl 流程注释，当前尚无 GFF；Ensembl Plants 未收录该物种",
        access="—",
        verdict="暂不可补（等待官方注释）",
        action="挂起，半年后复查 Ensembl/ENA；先转自注释",
    ),
    "4433": dict(
        grade="D",
        source="无（DToL 承诺待出）",
        detail="同 143，DToL 组装已出、注释未出",
        access="—",
        verdict="暂不可补（等待官方注释）",
        action="同 143",
    ),
    "1033": dict(
        grade="D",
        source="无",
        detail="Caragana arborescens 只有叶绿体基因组，核组装无注释",
        access="—",
        verdict="不可补",
        action="转自注释队列",
    ),
    "5751": dict(
        grade="D",
        source="无",
        detail="Vicia sativa 组装在 DDBJ BLWO01000001-BLWO01054083，genome info 在 Plant GARDEN，无 GFF；2021 论文只给 SRA/DDBJ",
        access="—",
        verdict="不可补",
        action="转自注释队列",
    ),
    "2826": dict(
        grade="D",
        source="无",
        detail="Lupinus mutabilis 有 2024 基因组论文（PMID 39264984），但注释未见公开库；Zenodo/Dryad 扫描无命中",
        access="—",
        verdict="不可补（注释未公开）",
        action="可尝试邮件索取；否则转自注释队列",
    ),
    "888": dict(
        grade="D",
        source="无",
        detail="Cajanus platycarpus 无注释；近缘 C. cajan 有 RefSeq（GCF_000230855.2）但非同物种，不能替代",
        access="—",
        verdict="不可补",
        action="转自注释队列",
    ),
    "5614": dict(
        grade="C",
        source="Plant GARDEN / DDBJ（Kazusa T2T 论文 DNA Res. 2025, dsae036）",
        detail="埃及车轴草 Helaly/Fahl 两品种近 T2T 组装（547.7/536.3Mb），Kazusa 体系通常随组装发布注释",
        access="Plant GARDEN 站点未测；DDBJ 国内可访问",
        verdict="待核（大概率可补）",
        action="先按物种在 Plant GARDEN 检索注释包，命中即下；否则走 DDBJ 组装页找 GFF",
    ),
}


def main():
    with open(JOB_TABLE, "r", encoding="utf-8", newline="") as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
    by_id = {}
    for row in rows:
        by_id.setdefault(row["show_id"], row)

    fields = [
        "rank", "show_id", "species", "order", "family", "gap_status",
        "current_genome", "source_grade", "public_source", "source_detail",
        "access_now", "verdict", "next_action",
    ]
    out_rows = []
    for rank, (show_id, info) in enumerate(PILOT.items(), start=1):
        row = by_id.get(show_id)
        if row is None:
            raise SystemExit("missing show_id in job table: %s" % show_id)
        out_rows.append({
            "rank": rank,
            "show_id": show_id,
            "species": row["Species"],
            "order": row["Order"],
            "family": row["Family"],
            "gap_status": row["status"],
            "current_genome": row["current_genome"],
            "source_grade": info["grade"],
            "public_source": info["source"],
            "source_detail": info["detail"],
            "access_now": info["access"],
            "verdict": info["verdict"],
            "next_action": info["action"],
        })

    os.makedirs(os.path.dirname(OUT_TSV), exist_ok=True)
    with open(OUT_TSV, "w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(out_rows)

    counts = {}
    for row in out_rows:
        counts[row["verdict"]] = counts.get(row["verdict"], 0) + 1
    print("rows:", len(out_rows))
    for key, value in counts.items():
        print("%s\t%d" % (key, value))


if __name__ == "__main__":
    main()
