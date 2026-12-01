# 运行代码

项目根目录只保留四个核心目录：

```text
D:\lab-task
├── 01_data
├── 02_processed_data
├── 03_code
└── 04_wgdi_dotplots
```

## 数据入口

- 所有来源的原始数据统一位于 `D:\lab-task\01_data`。
- 不再设置 `download`、`downloads` 或按来源划分的顶层目录。
- 每个物种目录内包含该物种的原始文件；来源平台的文件统一归入 `associated_files`。
- WGDI 四件套统一位于 `D:\lab-task\02_processed_data\<物种缩写>`，每套固定为：
  - `<物种缩写>.pep`
  - `<物种缩写>.cds`
  - `<物种缩写>.new.gff`
  - `<物种缩写>.lens`

## 代码入口

主流程代码位于：

```text
D:\lab-task\03_code\pipeline
```

同源比对默认读取四件套目录，无需把四件套再复制回代码目录。可通过环境变量
`PREPARED_DATA_ROOT` 指定其他四件套位置。

## 批量预处理齐全物种

`preprocess_complete_species.py` 从总表读取 `当前状态=complete` 的物种，校验已有
四件套，并只补齐缺失或结构无效的物种。默认只检查，不写文件：

```powershell
python D:\lab-task\03_code\preprocess_complete_species.py
```

生成缺失四件套：

```powershell
python D:\lab-task\03_code\preprocess_complete_species.py --process
```

`--process` 会重建缺失**或结构无效**的四件套：校验已通过的物种直接跳过，其余一律
重建（无需额外加 `--rerun-all`）。`--rerun-all` 用于强制重做已经有效的四件套，
这些物种会记入汇总的 `replaced_existing` 而不再是 `invalid_existing`。

保留率闸门：新生成的四件套若保留的基因比例低于 `--min-retention`（默认 0.5），
会计入 `pending` 并打印 `[LOW-RETENTION]`，不会被当作成功结果（文件保留在磁盘上，
修好输入后用 `--rerun-all` 重做）。`--allow-low-gene-exceptions` 命中的物种不受
该闸门约束；`--min-retention 0` 可完全关闭它。

如需重新生成全部 `当前状态=complete` 物种并替换已有四件套：

```powershell
python D:\lab-task\03_code\preprocess_complete_species.py --process --rerun-all
```

预处理默认只保留满足以下任一条件的非细胞器序列（严格大于，或关系）：
染色体长度大于 10 Mb（`.lens` 第二列），或携带代表基因数大于 500（`.lens` 第三列）。

## 已按规则排除的物种（2026-12-01）

下列 10 个物种的组装是 scaffold 级，没有任何核序列满足「长度 > 10 Mb 或代表基因数 > 500」，
因此按规则不进入 WGDI 四件套。数字取自源注释（核基因总数 / 最长序列 / 单序列最多基因）：

| 物种 | show_id | 核基因 | 最长序列 | 单序列最多基因 |
| --- | ---: | ---: | ---: | ---: |
| Ces 芋 | 1433 | 56238 | 3.03 Mb | 83 |
| Mpr 黑大豆 | 3127 | 63141 | 0.28 Mb | 47 |
| Tme 苜蓿 | 5616 | 119593 | 0.02 Mb | 4 |
| Zma | 6007 | 20859 | 2.65 Mb | 388 |
| Fal | 2014 | 28979 | 4.72 Mb | 374 |
| Nsc | 3231 | 36369 | 2.07 Mb | 271 |
| Pal | 4450 | 52298 | 2.08 Mb | 201 |
| Sfl | 5361 | 47481 | 5.10 Mb | 207 |
| Tsu | 5630 | 42704 | 2.88 Mb | 453 |
| Vsu | 5772 | 31707 | 3.66 Mb | 402 |

因此当前结果是 149 个 complete 物种中 **139 个有成套四件套**。这 10 个在审计里会以
`excluded_by_design` 标出并附带上述数字，不计为批次失败（退出码仍为 0）。

CES/Mpr/Tme 同时保留在 `LOW_GENE_THRESHOLD_EXCEPTIONS` 中，如果以后确实需要它们的
临时四件套，可以用 `--allow-low-gene-exceptions` 把两个阈值都置 0 后生成（保留率会
很低，Ces 实测 13%）；其余 7 个如需同等待遇，需要先加入该名单。

## 原始文件类型的自动处理

`preprocess_complete_species.py` 在找不到现成的 GFF/CDS/PEP 三件套时，会按顺序自动尝试：

1. **GBFF 路线**：目录中存在 `.gbff` / `.gbk` / `.gb` / `.genbank`（可压缩）时，按内容转换成 GFF3 + CDS + PEP。转换后的 region 行携带 LOCUS 中的真实长度，因此 `.lens` 长度准确。
2. **genome + GFF 路线**：存在基因组 FASTA（`.fna` / `.fa` / `.fasta` / `.fas`，可压缩）加带 CDS 的 GFF 时，按 CDS 坐标拼接、反向互补并翻译，派生 CDS 与 PEP。

两条路线都在 `03_code` 下的临时目录里派生，跑完自动清理，不写回 `01_data`。

能识别但无法派生的情况会明确报 `[DERIVE-FAIL]` 并计入 `pending`，不会中断整批：

- GBFF 属于只有序列、没有 CDS 注释的 GenBank 提交（常见于部分 GCA 组装）；
- GFF 是 5 列简化格式或 `gene_span` 格式，没有 CDS 行，无法从基因组提取。

GBFF 转换依赖 Biopython ≥ 1.83。

对于确实没有任何序列长度超过 10 Mb 或基因数超过 500 的碎片化组装，可显式生成临时四件套：

```powershell
python D:\lab-task\03_code\preprocess_complete_species.py `
  --species 1433,3127,5616 --process --rerun-all `
  --allow-low-gene-exceptions
```

该选项只对代码内明确列出的物种生效；它会把序列数限制在 `--max-sequences`（默认
200，对所有物种生效）之内，但不会放宽其他物种的长度/基因数过滤规则。

脚本只向 `02_processed_data\<物种缩写>` 写
`<缩写>.pep`、`<缩写>.cds`、`<缩写>.new.gff`、`<缩写>.lens`，不生成 QC、
映射表、拒绝表、索引或汇总报告。GTF 转换使用临时目录，完成后自动清理。

原始数据预处理代码位于：

```text
D:\lab-task\03_code\pipeline\code
```

默认预处理只向每个物种目录写入四个 WGDI 文件：

```text
<物种缩写>.pep
<物种缩写>.cds
<物种缩写>.new.gff
<物种缩写>.lens
```

默认不写 `clean_v2`、`.qc.json`、`.all.*`、`gene_map`、`chr_map`、
`rejected`、汇总索引或 SHA-256 清单。确实需要审计追溯时，可显式给 `run`
命令增加 `--write-reports`。

## WGDI 图

已有 WGDI PNG 图统一位于：

```text
D:\lab-task\04_wgdi_dotplots\<目录名>
```

- 自身比较使用单一物种缩写，例如 `Ako`、`Cbj`。
- 跨物种比较使用 `<左物种>_<右物种>`，例如 `Ako_Cbj`。
- 每个比较目录保留点图、共线性块、Ks 和峰值拟合图。
