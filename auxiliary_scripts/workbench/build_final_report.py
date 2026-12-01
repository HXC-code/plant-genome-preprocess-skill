# -*- coding: utf-8 -*-
import csv, os, collections

root = r'D:\lab-task'
wpath = os.path.join(root, '07_REPORTS', 'problem_species_78_worklist_20261123.tsv')
vpath = os.path.join(root, '07_REPORTS', 'annotation_validity_corrected_20261123.tsv')
dpath = os.path.join(root, '07_REPORTS', 'species_disposition_20261123.tsv')
out_tsv = os.path.join(root, '07_REPORTS', 'final_species_status_20261123.tsv')
out_md = os.path.join(root, '07_REPORTS', 'final_rescue_report_20261123.md')

work = list(csv.DictReader(open(wpath, encoding='utf-8'), delimiter='\t'))
valid = {r['showid']: r for r in csv.DictReader(open(vpath, encoding='utf-8'), delimiter='\t')}
disp = {r['showid']: r for r in csv.DictReader(open(dpath, encoding='utf-8'), delimiter='\t')}

blocked = {
 '1127': ('blocked_figshare', '注释锁在 Figshare 10.6084/m9.figshare.29262773.v2（366,381,285 B），API/网页/ndownloader/GSA Figshare 全部 403'),
 '1033': ('blocked_figshare', '注释在 Figshare 10.6084/m9.figshare.28426868（4,232,057,071 B），全部入口 403'),
 '1770': ('blocked_figshare', 'G3 补充数据 10.25387/g3.25671948 → gsajournals Figshare 25671948（894,495,807 B），403'),
}
annotation_no_genome = {
 '2716': ('annotation_only_genome_unresolved', '有 PGDD/CoGe 注释，但 CoGe 27408 只取到 6 MB 残缺序列，未获完整核 genome'),
 '4432': ('annotation_only_genome_unresolved', '有注释 simple5，官方 portal 404，未获匹配 genome'),
}

def status_of(r):
    sid = r['showid']
    v = valid.get(sid, {})
    st = v.get('status', '')
    if st in ('complete', 'complete_simple5'):
        return 'complete', v.get('note', '')
    if st == 'wgdi_ready_partial':
        return 'partial_wgdi', v.get('note', '')
    if sid in blocked:
        return blocked[sid]
    if sid in annotation_no_genome:
        return annotation_no_genome[sid]
    if r.get('category') == 'placeholder_no_data':
        return 'no_data', '无公开 genome、无 GFF/CDS/PEP'
    return 'no_public_annotation', '有 genome，但 NCBI/GWH/PGDD/CoGe/LegumeInfo/Ensembl/Figshare 未找到可用核注释'

rows = []
for r in work:
    st, ev = status_of(r)
    v = valid.get(r['showid'], {})
    rows.append({
        'batch': r.get('batch', ''),
        'showid': r['showid'],
        'species': r['species'],
        'original_category': r.get('category', ''),
        'final_status': st,
        'genome': v.get('genome', '') or r.get('genome_file', ''),
        'gff': v.get('gff', '') or r.get('gff_file', ''),
        'cds': v.get('cds', '') or r.get('cds_file', ''),
        'pep': v.get('pep', '') or r.get('pep_file', ''),
        'pair': v.get('pair', ''),
        'gff_type': v.get('gff_type', ''),
        'evidence': ev,
    })

with open(out_tsv, 'w', encoding='utf-8', newline='') as o:
    w = csv.DictWriter(o, fieldnames=list(rows[0].keys()), delimiter='\t')
    w.writeheader(); w.writerows(rows)

counts = collections.Counter(r['final_status'] for r in rows)
print(counts, len(rows))
by_batch = collections.defaultdict(collections.Counter)
for r in rows: by_batch[r['batch']][r['final_status']] += 1
for b in sorted(by_batch, key=lambda x:int(x)): print('batch',b,dict(by_batch[b]))

def esc(x): return (x or '').replace('|','/')

lines = []
lines.append('# 207 物种问题清单：78 个问题物种最终排查报告（2026-11-24 更新）')
lines.append('')
lines.append('## 一、最终结论')
lines.append('')
lines.append('78 个问题物种已全部过完公开来源排查，结果分为六类：')
lines.append('')
lines.append('| 结论 | 数量 | 说明 |')
lines.append('|---|---:|---|')
lines.append('| 四件套完整 | %d | genome + GFF/simple5 + CDS + PEP 全部落盘并登记，可进 WGDI |' % counts.get('complete',0))
lines.append('| 可进 WGDI 的部分注释 | %d | 有 genome + 可配对的 gene models + CDS/PEP，但覆盖不全 |' % counts.get('partial_wgdi',0))
lines.append('| Figshare 403 锁死 | %d | genome 有，注释文件公开但下载被 403 |' % counts.get('blocked_figshare',0))
lines.append('| 有注释、缺匹配 genome | %d | 注释可下，但公开 genome 不完整/找不到 |' % counts.get('annotation_only_genome_unresolved',0))
lines.append('| 有 genome、无公开核注释 | %d | 只能进 WGDI 的 genome-only，不能做共线性 |' % counts.get('no_public_annotation',0))
lines.append('| 无 genome、无注释 | %d | 占位/无公开数据 |' % counts.get('no_data',0))
lines.append('| **合计** | **78** | |')
lines.append('')
lines.append('判断口径：不把跨来源、坐标对不上的 GFF 硬拼；不以“下载返回 200”当作有注释；不以叶绿体 GFF 冒充核注释。')
lines.append('')
lines.append('## 二、本轮新增完成（9 个：两批）')
lines.append('')
lines.append('1. **1121 *Ceratonia siliqua***：纠正 NCBI 组装号，改用 `GCA_055554145.1`（492.5 Mb，12 条染色体），配 GitLab `carob_genome.gff3.gz`；25/25 seqid 对齐，26,547 genes / 30,295 mRNAs，全部 ATG、0 内部终止。')
lines.append('2. **2181 *Glycine cyrtoloba***：LegumeInfo `G1267.gnm1.ann1.HRFD` + `CAJQJG01` genome；20/20 Chr 对齐，55,362 genes，54,991 ATG、0 内部终止。')
lines.append('3. **2222 *Glycine syndetika***：LegumeInfo `G1300.gnm1.ann1.RRK6` + `CAJQJU01` genome；20/20 Chr 对齐，54,366 genes，54,072 ATG、0 内部终止。')
lines.append('4. **5905 *Zantedeschia elliottiana***：ENA WGS `JARZZO01` genome（1.15 Gb，308 seqs）+ 官方注释；108/108 seqid 对齐，36,165 genes，官方 CDS/PEP 36,165 条。')
lines.append('5. **1629 *Dalbergia odorifera***：GigaDB 100760 genome 384 条序列（10 条 chr + 374 scaffold，638.3 Mb）+ simple5 注释；175/175 seqid 全命中，30,092 个 gene models，官方 CDS/PEP 各 30,092 条。')
lines.append('6. **2578 *Inga oerstediana***：Ensembl `GCA_963210345.1`（drIngOers1.1，2024_04）的 `genes.gff3.gz` + `pep.fa.bgz` + `unmasked.fa.bgz`；genome 970,582,722 bp/31 seqs，simple5 52,164 transcripts/33,334 genes，24/24 注释 seqid 命中；CDS/PEP 52,164，CDS 翻译与官方 PEP 52,164/52,164 全匹配，0 内部终止。')
lines.append('7. **2986 *Medicago arabica***：Ensembl `GCA_946800305.1`（drMedArab1.1，2024_02）；genome 515,505,002 bp/107 seqs，simple5 32,674 transcripts/24,619 genes，28/28 seqid 命中；CDS/PEP 32,674，官方 PEP 全匹配，0 内部终止。')
lines.append('8. **5617 *Trifolium occidentale***：改用 Ensembl `GCA_964059555.1`（drTriOcci1.hap1.1，2025_01）的配套组装，不再用本地错误的 `GCA_012979555.1` 旧组装；genome 577,810,552 bp/68 seqs，simple5 34,055 transcripts/25,534 genes，16/16 seqid 命中；CDS/PEP 34,055，0 内部终止。Ensembl 官方 PEP 只有 canonical 21,217 条，其余 12,838 条由 GFF CDS 翻译补齐，已在表中注明。')
lines.append('9. **2989 *Medicago lupulina***：Ensembl `GCA_958299785.1`（drMedLupu1.1，2024_02）；genome 575,430,454 bp/18 seqs，simple5 36,014 transcripts/27,424 genes，8/8 seqid 命中；CDS/PEP 36,014，36,013/36,014 与官方 PEP 一致，0 内部终止。')
lines.append('')
lines.append('加上此前已完成的 612、4289、4309、4、485、512，**78 个问题物种中已有 15 个四件套完整**。')
lines.append('')
lines.append('## 三、可进 WGDI 的一个部分成功')
lines.append('')
lines.append('- **193 *Ammopiptanthus nanus***：GigaDB `final.genome.fasta` 与 `EVM.final.gene.gff3` 有 50/633 个 contig 对不上（4,218/37,173 个 mRNA 无法落位）。保留 583 个可配对 contig，输出 32,955 个 mRNA/CDS/PEP；31,449 ATG、0 内部终止，可进 WGDI，但不是全量。')
lines.append('')
lines.append('## 四、仍然无法完成的 62 个')
lines.append('')
lines.append('### 4.1 Figshare 403 锁死（3 个）')
lines.append('')
lines.append('- **1127 *Cercis chuniana***：注释 DOI `10.6084/m9.figshare.29262773.v2`，366,381,285 B；Figshare API、网页、ndownloader、gsajournals 全部 403。genome 已从 GWH 拿到（`GWHGEBL00000000.1`，347.7 Mb，7 条染色体），只缺注释。')
lines.append('- **1033 *Caragana arborescens***：注释 DOI `10.6084/m9.figshare.28426868`，4,232,057,071 B；Figshare 全入口 403。GWH 只有 C. bicolor / erinacea / jubata / opulens。')
lines.append('- **1770 *Drepanocaryum sewerzowii***：数据 DOI `10.25387/g3.25671948` → gsajournals Figshare 25671948，894,495,807 B；403。')
lines.append('')
lines.append('### 4.2 有注释、缺匹配 genome（2 个）')
lines.append('')
lines.append('- **2716 *Lemna minor***：CoGe gid 27408 序列只取到 6 MB 残缺片段，不是完整核 genome；注释在。')
lines.append('- **4432 *Potamogeton acutifolius***：注释 simple5 在，官方 portal 404，未获匹配 genome。')
lines.append('')
lines.append('### 4.3 有 genome、无公开核注释（32 个）')
lines.append('')
lines.append('这 32 个的 genome 已在本地或 GWH，逐一查过 NCBI assembly/GFF、GWH、PGDD、CoGe、LegumeInfo、Ensembl Plants、Figshare/Zenodo，未找到坐标可配对的核注释。典型：1085 *Castanopsis sieboldii*、1705 *Dicorynia guianensis*、2184 *Glycine latifolia*、3067 *Mimosa pudica*、4301 *Piper nigrum*、4579 *Pueraria montana*、4956 *Senna siamea*。')
lines.append('')
lines.append('注：2578/2986/5617 已通过 Ensembl 按 GCA 分目录的入口补齐，改用与 GFF 同一组装的 `unmasked.fa.bgz`，没有拿 PGDD 注释去硬拼本地 NCBI 组装。PGDD 仍有多个物种的 BED/CDS/PEP，其中 4301 的 BED 用 `NC_084852.1` 染色体，而本地 `GCA_056825445.1` 是 360k contig 的 contig 级组装；4579/4956/2712 的 BED+CDS+PEP 可用，但还需配到与 BED 同一组装的 genome，尚未落盘。')
lines.append('')
lines.append('### 4.4 无 genome、无注释（25 个）')
lines.append('')
lines.append('原 `placeholder_no_data` 26 个中，2989 *Medicago lupulina* 已由 Ensembl 补齐；其余 25 个未找到可下载的核 genome，也没有 GFF/CDS/PEP；其中多数只有叶绿体 GFF 或零散 SRA。')
lines.append('')
lines.append('## 五、逐物种清单')
lines.append('')
lines.append('完整 78 行见 `final_species_status_20261123.tsv`，字段包括 batch、showid、物种、原类别、最终状态、四件套文件名、配对率、证据。')
lines.append('')
lines.append('| 批次 | 完整 | 部分 | 403 | 缺 genome | 无注释 | 无数据 |')
lines.append('|---|---:|---:|---:|---:|---:|---:|')
for b in sorted(by_batch, key=lambda x:int(x)):
    c = by_batch[b]
    lines.append('| %s | %d | %d | %d | %d | %d | %d |' % (b, c.get('complete',0), c.get('partial_wgdi',0), c.get('blocked_figshare',0), c.get('annotation_only_genome_unresolved',0), c.get('no_public_annotation',0), c.get('no_data',0)))
lines.append('')
lines.append('## 六、关键坑与复用入口')
lines.append('')
lines.append('- **Ensembl 按 GCA 分目录（本轮关键入口）**：`https://ftp.ebi.ac.uk/pub/ensemblorganisms/GCA/<三位分组的GCA数字>/<版本>/ensembl/<release>/`。`geneset/` 下有 `genes.gff3.gz`、`pep.fa.bgz`、`cdna.fa.bgz`，`genome/` 下有 `unmasked.fa.bgz`；必须用同一 release 的 genome，不能拿 GFF 去配 NCBI 同名组装。物种清单看 `species.json`（56.9 MB），按 `assembly.accession` 精确匹配；已用该清单对剩余 63 个未完成物种复查，无新增精确匹配。')
lines.append('- **GWH FTP**：`download.big.ac.cn` 匿名登录，`/gwh/Plants/<Species_accession>`；绝大多数只有 genome，GFF 多为叶绿体，不能当核注释。')
lines.append('- **LegumeInfo**：`https://data.legumeinfo.org/Glycine/`，`annotations/<Gxxx.gnm1.ann1...>/gene_models_main.gff3.gz` + `cds.fna.gz` + `protein.faa.gz`；2181/2222 已按 20 条 Chr 长度一一映射。')
lines.append('- **ENA WGS**：`https://www.ebi.ac.uk/ena/browser/api/fasta/<WGS contig>` 会 302 到 `ftp.ebi.ac.uk/pub/databases/ena/wgs/public/<3字母>/<前缀>01.fasta.gz`；5905 用此入口解决 genome。')
lines.append('- **PGDD**：总表 `https://plantgenome.uga.edu/genomes` 有 21 个目标物种；BED 路径 `/genome/<Abbr>/download/bed`，CDS 是 **大写** `/download/CDS`，PEP 是小写 `/download/pep`；服务器单连接约 10 KB/s，60 MB CDS 需十几分钟，大批量不现实。')
lines.append('- **Figshare**：`10.6084/m9.figshare.*` 和 `gsajournals.figshare.com` 在本机网络下全部 403，DataCite 只有 DOI 和大小，没有文件 id，无法直链。')
lines.append('')
lines.append('## 七、结论边界')
lines.append('')
lines.append('“全部找完”按“全部公开入口排查并给出结论”执行，不等于“全部补齐”。对无公开核注释的 32 个、无数据的 25 个、Figshare 403 的 3 个、缺 genome 的 2 个，没有伪造或跨组装硬拼；需要作者补数据、机构网络或 Figshare 授权后才能继续。')
lines.append('')
lines.append('已落盘的数据在 `D:\\lab-task\\01_DATA_DOWNLOAD\\data\\downloads\\`，登记表在 `D:\\lab-task\\07_REPORTS\\`。')

open(out_md, 'w', encoding='utf-8').write('\n'.join(lines) + '\n')
print('wrote', out_md, out_tsv)
