# Prepare：原始下载 → WGDI 四件套

目录：输入契约 / 过滤规则 / 输出契约 / 命名 / 不可妥协规则。

## 通用单物种入口（推荐外部用户使用）

无需项目目录模板或 Excel 总表，直接把任意目录交给 `inspect`（只读探查）与 `preprocess-species`（生成四件套）：

```powershell
# 1. 只读探查目录里是原始数据还是现成四件套
python -m pgci_preprocess inspect --path <原始数据或四件套目录>

# 2. 单物种直接预处理（支持 GFF+CDS+PEP、GTF、GBFF 或 genome+GFF 自动派生）
python -m pgci_preprocess preprocess-species `
  --species "Arabidopsis thaliana" `
  --input-dir <原始物种目录> `
  --output-dir <四件套输出根目录>
```

可用 `--gff` / `--cds` / `--pep` / `--genome` / `--gbff` 显式覆盖自动识别结果，用 `--code` 指定缩写（默认按拉丁名生成）。

## 项目模式输入

多物种长期维护项目根目录包含：

```text
data/downloads/{show_id}_{Order}_{Family}({Species})/
resources/download_inventory.tsv
resources/species_abbreviations.tsv
```

GTF、GBFF、genome+GFF 可在 `prepare` 阶段转换或提取。gzip/bzip2/xz/单成员 ZIP
按魔数识别，后缀只是提示。**永不修改或删除 `data/downloads` 下的文件。**

## 命令

```powershell
python -m pgci_preprocess prepare --project-root <root> --source-status <status.tsv> --expected-count 20
python -m pgci_preprocess batch   --project-root <root> --source-status <status.tsv> --expected-count 20
python -m pgci_preprocess run     --project-root <root> --species 996
python -m pgci_preprocess validate --project-root <root> --no-compat-links
```

`--species` 接受 `996`、`s996` 或缩写 `Cru`。先跑一个代表物种，再上整批。
`run` 默认不覆盖已有输出，重跑显式加 `--overwrite`。

总表驱动批量预处理（可选 Excel 总表工作流）走 `prepare-batch`：

```powershell
python -m pgci_preprocess prepare-batch --lab-root <实验根> --process
python -m pgci_preprocess prepare-batch --lab-root <实验根> --species 3168,3170 --status not_public --process
```

只审计不加 `--process`；`--rerun-all` 强制重做已有效的四件套。

## 序列过滤（严格 OR，硬过滤）

非细胞器序列进入四件套的条件（满足其一，严格大于）：

- 长度 > 10,000,000 bp（lens 第 2 列）；
- 代表基因数 > 500（lens 第 3 列）。

细胞器无论长短一律排除。primary-chromosome 标记与覆盖率回填都不得重新带回
双不达标的序列。合格序列超过 `--max-sequences`（默认 200）时按基因数截取，
QC 记 `truncated=true` 与 `eligible_sequences`。

`--coverage`（默认 0.90）是 `wgdi_ready=yes` 的保留率门槛（进入 WGDI 集的基因数 /
全部非细胞器代表基因数）；≥50% 为 `marginal`，<50% 为 `no`。
`validate` 默认把 `ready=no` 判 FAIL；仅归档复核时加 `--allow-not-ready`。

## 输出契约

默认每物种只写四件套：

```text
analysis_v2/{code}/{code}.pep  {code}.cds  {code}.new.gff  {code}.lens
```

`--write-reports` 才写 QC、`.all.*`、映射表、拒绝表、索引与哈希清单。
四件套必须成套使用，不得把过滤后的 GFF 与未过滤的 CDS/PEP 混用。
格式细节见 [wgdi-input-contract.md](wgdi-input-contract.md)。

## 命名

目录名、文件名、基因 ID 一律用缩写（`show_id` 只是内部主键）。缩写来自
`resources/species_abbreviations.tsv`：属名首字母 + 种加词两字母，冲突换组合、
再加长；表内已有 show_id 沿用表内 code。基因 ID 形如 `Mun1g0001`，
FASTA 头行带 `source_gene=<原始ID>`。旧 `s<show_id>` 产物用
`migrate-artifacts`（先 `--dry-run`）迁移。

## 不可妥协规则

1. 一基因一代表转录本：最长蛋白 → 最长 CDS → 稳定 ID 顺序。
2. 拒绝内部终止、非 3 倍数 CDS、空序列、非法字符、翻译不一致。
3. 细胞器不进 WGDI 输入；拒绝多核基因组 taxon 污染。
4. 基因 ID 跨物种唯一；原始 ID 保留在映射文件。
5. 分阶段写输出，绝不改原始输入。
6. 清单为空、不全、过期或缺失时失败关闭。
7. 多候选 GFF 时显式钉住三件套，不靠"最大文件赢"。

验收规则细节见 [validation-rules.md](validation-rules.md)。