# -*- coding: utf-8 -*-
"""Generate the pilot-20 annotation-gap report."""
import csv
import os
from collections import Counter

TSV = r"D:\lab-task\01_DATA_DOWNLOAD\resources\annotation_gap_pilot20_20261123.tsv"
OUT = r"D:\lab-task\07_REPORTS\annotation_gap_pilot20_20261123.md"

HEAD = """# 注释缺口试点（20 个物种）核查报告

- 日期：2026-11-23
- 项目：PGCI 植物基因组比较（D:\\lab-task）
- 基底：`01_DATA_DOWNLOAD/resources/current_gap_jobs.tsv`；缺口 65 行（braker_needed 39 + liftoff_candidate 25 + 1 重复 key，去重 64 个物种）
- 政策：`07_REPORTS/annotation_source_policy_20261119.md` —— 只接受公开下载的注释，且必须与 genome 同组装版本
- 逐物种结论表：`01_DATA_DOWNLOAD/resources/annotation_gap_pilot20_20261123.tsv`

---

## 一、先给结论

**能补，但只能补一小部分。** 20 个样本里：

| 判定 | 数量 | 含义 |
|---|---|---|
| 本机现在就能下、且已验证同组装 | 1（191 已入库） | Zenodo 直连可下 |
| 本机可下，但需补配套基因组/派生 CDS | 3（2718、5361、3304） | 注释已在手或在下，差最后一步 |
| 有明确公开来源，但当前网络下不动 | 3（198、5905、5364） | figshare / 期刊附件 403 |
| 有来源，但导出流程没打通 | 2（485、5976） | CoGe / Science Data Bank |
| 待核实（大概率有） | 1（5614） | Plant GARDEN / DDBJ 路由 |
| 公共渠道确实没有注释 | 10 | 只能自注释或问作者 |

换算成比例：**20 个样本里 10 个（50%）存在公开注释来源，其中 4 个（20%）本机可直接取回**。

但要注意样本偏差：这 20 个是我挑的“比较像有论文”的物种。把全部 65 个物种按同样的五个公共渠道（NCBI / GWH / Ensembl Plants / Zenodo / Dryad）系统扫一遍，只有 **4 个物种（6%）** 有可直接下载的注释。所以对剩下 45 个的现实预期是：**能补的比例不超过 15%，本机能直接下的大概 6%–9%**。

**一句话回答**：剩下的 65 个缺口，靠“公开渠道捡现成注释”最多再补 8–10 个（含换网络后的 figshare/期刊附件）；其余 55 个左右必须自己跑 BRAKER/Liftoff，或者挂起等官方注释。

---

## 二、系统级盘点结果（65 个物种全量，不是抽样）

| 渠道 | 覆盖情况 | 结果 |
|---|---|---|
| NCBI GenBank/RefSeq | 95 个候选组装、56 个物种有组装 | **0 个带 `_genomic.gff.gz`**；95/95 FTP 目录可读，只有 genome/gbff/fna；全部没有 RefSeq(GCF) 版本 |
| CNCB GWH | 29 条 GWH 组装 + 134 条 NCBI 记录 | 核级（≥80 Mb）124 条，**带 GFF+CDS+Protein 的仅 1 条，且是假阳性**（Robinia pseudoacacia 命中 GCA_009835225.1，实际指向蚜虫 *Aphis craccivora*） |
| Ensembl Plants | 267 个物种 | 命中的全是栽培参考种（trifolium_pratense、medicago_truncatula、vicia_faba 等），**本批野生物种 0 命中** |
| Zenodo / Dryad | 65 物种串行全扫 | 9 个命中，**4 个是可用注释包**（AMO、Lemna minuta、Sophora flavescens、Ormosia henryi），其余 5 个是噪音（短读组装、群体遗传、质体、RADseq） |
| 文献 / 其他库 | 只对 20 个样本做了检索 | 额外 6 条线索：figshare 2、BMC 附件 1、CoGe 1、Science Data Bank 1、Plant GARDEN 1 |

---

## 三、20 个样本逐条结论

"""

TAIL = """
---

## 四、已经落地的动作（不是纸上结论）

### 191 Ammopiptanthus mongolicus —— 已入库，状态已改 complete

- 来源：Zenodo record 22992204（Plant Communications 2024，doi:10.1016/j.xplc.2024.100891）
- 关键发现：记录里的 `AMO.proteins_and_annotations.gff3.gz`（42.7 MB）**不是结构性注释**，是 InterPro 蛋白功能注释（351,426 条 `protein_match` + 44,360 条 `polypeptide`，没有染色体坐标）。真正的结构注释是另一个文件 `AMO.proteins.gff.gz`（7.1 MB，EVM 基因模型）。
- 组装一致性：Zenodo 的 `AMO_genome_v1.0` 与本地 GWH `GWHERPV00000000` 是同一套组装。GFF 用 Chr01–Chr09/ChrM/ChrC 命名，本地基因组用 GWHERPV00000001–09/010/011；按染色体长度一一对上，最大差 0.05 Mb（103.79/103.80、103.48/103.48、90.57/90.57、90.55/90.55、88.23/88.28、87.11/87.11、85.06/85.06、76.44/76.46、67.64/67.66）。
- 处理：把 GFF 的 seqid 机械改名为 GWHERPV 编号（基因模型本身不动），丢掉 6,608 行落在 `scaffold_*` 上的记录（706 个基因，本地基因组里没有同名的 scaffold，无法映射）。
- 入库结果：`manual_annotation/191_Ammopiptanthus_mongolicus.{gff3,cds.fa,pep.fa}.gz` + manifest；**834,612 行、46,905 个基因、11 个 seqid、seqid 覆盖 100%**；CDS 与 PEP 各 60,946 条且 ID 完全一致（Jaccard = 1.0），CDS 集合与 GFF 的 mRNA 集合完全一致。
- 状态表：191 从 `braker_needed` 改为 `complete`，`missing_roles` 清空，`current_bundle=manual`。全库 complete 由 110 → 111。

### 2718 Lemna minuta —— 注释已下完，但配对组装不是本地这套

- 来源：Zenodo record 20684443；已下完 gff3（63.7 MB）、CDS（26.4 MB）、Protein（9.0 MB）。
- 注释本身自洽：AUGUSTUS，22,480 基因 / 22,480 转录本，CDS 与 PEP 各 22,480 条且 ID 完全一致。
- **卡点**：注释用 `LmChr1–LmChr21`，本地基因组 `GCA_024174645.1`（Salk）是 2,381 条序列、总长 343.7 Mb 的 scaffold 级组装，最长 23.43 Mb；GFF 最长染色体 20.86 Mb，长度谱对不上（最大偏差 0.68 Mb）。判定为**不同组装**，必须下 Zenodo 自带 assembly（315 MB）才能凑成整包，不能硬配。

### 5361 Sophora flavescens —— 注释在下，大概率不用下 2.1 GB 基因组

- 来源：Zenodo record 7750935；gff3（71 MB，纯文本）与 proteins（26 MB）在下载队列里。
- GFF 是 MAKER 注释，seqid 为 `Chr1…Chr11` + `scaffold_0011…`；本地 `GCA_030762895.1`（ZD_Sfla_1.0）是 `CM061062–CM061070`（9 条染色体）+ `JAUPTC…scaffold_0010…`。
- **scaffold 命名完全同构**（都是 `scaffold_00NN`），说明是同一套 ZD Sfla_1.0 组装，只是染色体被改名。等 gff 下完按长度做 Chr→CM 映射即可；CDS 可由本地基因组 + GFF 用 gffread 抽取（无需 2.1 GB 的 Zenodo genome）。

### 3304 Ormosia henryi —— 注释早就在本地，缺的是同款基因组

- 本地 `manual_annotation/` 已有 2026-11-13 从 Figshare 28530701 拿到的 gff3/cds/pep（822,577 行、180,038 基因、162 个 scaffold），manifest 里明确写着 `assembly_match=no`、`seqid_overlap_with_current_genome=0.0%`、`status=needs_genome_pairing`。
- 当前顶层基因组是 `GCA_052324765.1`（829 MB），与注释不同源。
- 新线索：Zenodo 18093271 的 `05.ANO.zip`（258 MB，已在下载）与 18417028 的 `01.Annotation.zip`（1.33 GB）。优先赌 258 MB 的包里带基因组，能把已有注释配上。

---

## 五、卡在哪（按可解决程度排序）

| 卡点 | 影响物种 | 现状 | 破解办法 |
|---|---|---|---|
| figshare 全域 403 | 198 Amorphophallus albus、5905 Zantedeschia elliottiana、3304（备用） | `figshare.com`、`api.figshare.com/v2`、`ndownloader.figshare.com` 全部返回 520 字节 nginx 页，不是验证码，疑似地域封锁；浏览器通道导航也超时 | 换出口 IP（校园网/境外代理/云主机）；或让有外网的人按 DOI 代下 |
| 期刊附件 403 | 5364 Sophora koreensis（BMC GFF zip） | PMC / Springer / EuropePMC 全 403 | 同上；或走 PMC OA 的 OAI 批量取包 |
| CoGe 导出流程 | 485 Aristolochia contorta | 站点 200 可访问，但 `/api/v1/genomes/search` 恒报 “Search term is shorter than 3 characters”，网页 GenomeList 拿不到 gid | 用浏览器登录 CoGe 网页版，按物种过滤后 Export→GFF 手工导出 |
| Science Data Bank 页面 | 5976 Zenia insignis | 站点首页 200，但 DOI 解析 404、OAI `idDoesNotExist`、检索页 404 | 站内按拉丁名检索；或邮件问通讯作者要 DOI 直链 |
| 网络带宽 | 2718（需 315 MB 基因组）、5361（可绕过）、3304（258 MB/1.33 GB） | Zenodo 单流实测 0.04–0.3 MB/s，4 路并行约 0.5–0.6 MB/s | 夜间挂机；或用 vm/云主机（境外出口通常更快） |

---

## 六、建议的下一步（按性价比）

1. **先把手上这 4 个做完**（预计今晚能收）：
   - 5361：gff 下完 → Chr→CM 长度映射 → gffread 抽 CDS → 入库；
   - 3304：05.ANO.zip 下完 → 若含基因组，与本地已有注释配对 → 入库；
   - 2718：再下 315 MB 的 Zenodo assembly → 整包入库；
   - 191 已完成。
   做完后 complete 会到 110 + 4 = 114。
2. **换出口 IP 抢 figshare 这 3 个**（198、5905、5364）：这 3 个一旦拿到就是现成的四件套/三件套，性价比最高。建议在云主机或校园网环境重试一次，不必改代码，只要把 URL 换掉。
3. **CoGe / SciDB 这 2 个走人工**：浏览器手工导出一次，摸清路径后写成脚本。
4. **剩下 55 个左右不要等**：直接排进自注释队列（BRAKER3 + 同物种 RNA-seq），或者按“等官方注释”挂起（143、4433 这类 DToL 物种，论文已承诺 Ensembl 流程会出注释，半年后复查即可）。

---

## 七、证据文件

| 文件 | 内容 |
|---|---|
| `01_DATA_DOWNLOAD/resources/annotation_gap_pilot20_20261123.tsv` | 20 个物种逐条结论（来源、可达性、判定、下一步） |
| `work/ncbi_gap_assemblies.tsv` | 95 条 NCBI 候选组装 |
| `work/ncbi_gap_ftp_check.tsv` | 95 条 FTP 探测（has_gff 全 False） |
| `work/gwh_gap_sweep.tsv` | 163 条 GWH/NCBI 记录（1 条假阳性带 GFF） |
| `work/repo_gap_sweep.tsv` | 65 物种 Zenodo/Dryad 扫描（9 命中 / 4 可用） |
| `work/verify_amo.json` | 191 校验明细（seqid 11/11、CDS=PEP） |
| `work/verify_lmin.json` | 2718 校验明细（22,480 基因、CDS=PEP、seqid 0 命中） |
| `work/install_amo_bundle.py` | 191 入库脚本（含 seqid 改名映射） |
| `DATA/data/downloads/191_.../manual_annotation/191_Ammopiptanthus_mongolicus.manifest.tsv` | 191 入库清单（sha256） |
"""


def main():
    with open(TSV, "r", encoding="utf-8", newline="") as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))

    lines = ["| # | show_id | 物种 | 缺口状态 | 判定 | 来源 |", "|---|---|---|---|---|---|"]
    for row in rows:
        source = row["public_source"].replace("|", "/")
        lines.append("| %s | %s | %s | %s | **%s** | %s |" % (
            row["rank"], row["show_id"], row["species"], row["gap_status"],
            row["verdict"], source,
        ))

    counts = Counter(row["verdict"] for row in rows)
    tail = "\n判定分布：" + "、".join("%s %d" % (k, v) for k, v in counts.most_common()) + "\n"

    content = HEAD + "\n".join(lines) + "\n" + tail + TAIL
    os.makedirs(os.path.dirname(OUT), exist_ok=True)
    with open(OUT, "w", encoding="utf-8") as handle:
        handle.write(content)
    print("written", OUT, len(content), "bytes")


if __name__ == "__main__":
    main()
