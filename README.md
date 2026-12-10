# Plant Genome Preprocess Skill

面向植物比较基因组学的 Codex skill：把原始 GFF/GTF/GBFF、genome、CDS 和蛋白
FASTA 整理为可追溯、可验证的 WGDI 四件套，并继续执行 DIAMOND/BLAST、WGDI
点图、共线性块和可选 Ks 分析。

当前版本：**3.11.0**

```text
发现输入
  → 配对同一套组装
  → 选择代表转录本
  → 拼接和翻译 CDS
  → 严格筛选 WGDI 序列
  → 生成并验证四件套
  → 人工确认染色体数
  → 同源比对与 WGDI
```

所有判断都留下证据：输入指纹、拒绝原因、QC、染色体映射、基因映射和运行状态。

## 3.11.0 的新增能力

- 新增 `code/tools/filter_tandem.py`：离线过滤 blockinfo 中的串联重复块，
  `--min-length` 可同时剔除基因对数不足的短线块（局部复制/弱共线性）。
- `[peaksfit]` 改读 tandem 过滤后的 `bi.tf.csv`，Ks 拟合与 `kspeaks`/`blockks`
  同口径；`WGDI_TANDEM=true` 时不删任何块。
- 新增 `WGDI_MIN_BLOCK`（默认 0）：块内基因对数下限，纳入断点续跑指纹。
- 新增 `source-manifest build/verify`：冻结物种索引的角色级来源清单
  （SHA-256、内容格式、转换链），修复仅凭证据 TSV，不改原始文件。

```bash
# 只去串联重复（与 WGDI tandem=false 同口径）
python code/tools/filter_tandem.py Ako.bi.csv Ako.bi.tf.csv
# 严格版：再剔除基因对数 < 10 的短线块
python code/tools/filter_tandem.py Ako.bi.csv Ako.bi.tf.csv --min-length 10
# 执行器内启用（默认 0 = 不按长度过滤）
WGDI_MIN_BLOCK=10 bash 3run_wgdi.sh all
```

## 3.10.0 的新增能力

- 序列过滤改为严格 OR 规则：长度 **> 10 Mb** 或代表基因数 **> 500**。
- `target_coverage` 成为真正的 readiness 门槛，默认要求保留至少 90% 基因。
- `max_sequences` 截断可观测，QC 记录 `eligible_sequences`、`kept_sequences` 和
  `truncated`。
- CDS 拼接使用 GFF `phase`，裁掉 5' 端不完整密码子；未知 strand 的行按计数跳过，
  不再中止整份注释。
- 新增 `--require-complete-cds`，只接受同时具备起始密码子和终止密码子的模型。
- 代表转录本改为“最长蛋白 → 最长 CDS → 稳定 ID”的确定性规则。
- 新增 `--exclude-scaffolds`，按注释染色体标记而非仅凭文件名识别染色体。
- 新增可选 `gffread` 后端，并强制通过 95% 映射率和 95% ORF 自洽率闸门。
- 新增 `toolchain`、`gffread-format` 和 `misnamed-data` 命令。
- 新增点图物种标签规则：图中使用 `O. sativa`，文件名继续使用 `Osa`。

上游的 `sequence_mode`、人工裁决、单层 `wgdi_input/` 布局、跨机器扫描和阶段级
断点续跑保持不变。

## 适用场景

- 单个物种的注释标准化与 WGDI 输入生成。
- 数百到数千个植物基因组的批量预处理和重启。
- 修复 `.gff3.txt`、角色混淆、多套组装候选和压缩输入等问题。
- 在真实运行 DIAMOND/WGDI 前，检查四件套结构、ID 和 SHA-256。
- 需要物种内或物种间共线性图、Ks 块和可追溯实验记录的项目。

不适用的工作：

- 仅凭序列相似性做完整的系统发育或 WGD 生物学结论。
- 用 BUSCO 或注释质量检查替代科学判断。
- 不经过人工确认就假定所有组装都是完整染色体级。

## 安装

要求 Python 3.11 或更高版本。

```bash
git clone https://github.com/HXC-code/plant-genome-preprocess-skill.git
cp -R plant-genome-preprocess-skill "$HOME/.codex/skills/plant-wgdi-preprocess"
cd "$HOME/.codex/skills/plant-wgdi-preprocess/pipeline/code"
python3 -m pip install -e ".[gbff]"
```

Windows PowerShell：

```powershell
git clone https://github.com/HXC-code/plant-genome-preprocess-skill.git
Copy-Item .\plant-genome-preprocess-skill `
  "$HOME\.codex\skills\plant-wgdi-preprocess" -Recurse
cd "$HOME\.codex\skills\plant-wgdi-preprocess\pipeline\code"
python -m pip install -e ".[gbff]"
```

普通 GFF/FASTA 预处理只依赖 Python 标准库。GTF/GBFF 转换和完整测试需要
Biopython。

## 下游工具

| 功能 | 工具 | 是否必需 |
| --- | --- | --- |
| 预处理四件套 | Python 3.11+ | 是 |
| GBFF/GTF 转换 | Biopython | GBFF/GTF 时必需 |
| CDS/PEP 备用提取 | gffread | 可选 |
| 同源比对 | DIAMOND 或 BLAST+ | 进入同源阶段时必需 |
| 点图/共线性 | `wgdi==0.75` | 进入 WGDI 阶段时必需 |
| Ks 分支 | MUSCLE、PAML `yn00`、Perl、PAL2NAL v14 | 仅在启用 Ks 时必需 |
| Shell 入口 | Linux/WSL Bash，或 Windows Git Bash | 运行 Shell 入口时必需 |

先检查当前机器实际能看到哪些工具：

```bash
python3 -m pgci_preprocess toolchain
python3 -m pgci_preprocess toolchain --json
```

扫描会检查当前 `PATH`、conda `envs/*/bin|Scripts` 和 WSL 登录 shell。缺失的
`gffread`、BLAST 或 DIAMOND 不一定阻止预处理。

## 快速开始

### 1. 扫描一台新机器或新数据目录

```bash
python3 /path/to/plant-wgdi-preprocess/pipeline/discover.py \
  /path/to/raw-data \
  --project-root /path/to/project
```

数据已经在项目的 `data/` 下时，可以省略数据路径：

```bash
python3 /path/to/plant-wgdi-preprocess/pipeline/discover.py
```

Windows：

```powershell
python <skill>\pipeline\discover.py E:\raw_data --project-root D:\plant_project
```

`discover` 会按内容识别文件角色，避免把 CDS FASTA 当成 genome，或把错误后缀的
GFF 当成普通文本。结果写入 `metadata/`，并保存项目根指针。

### 2. 建立项目并登记数据

```bash
python3 -m pgci_preprocess init-project --project-root /path/to/project

python3 -m pgci_preprocess init-project \
  --project-root /path/to/project \
  --show-id 2848 \
  --scientific-name "Morus notabilis" \
  --order Rosales \
  --family Moraceae \
  --genome genome.fasta.gz \
  --gff annotation.gff3.gz \
  --cds cds.fa.gz \
  --pep pep.fa.gz
```

批量项目把物种目录放到：

```text
data/<show_id>_<Order>_<Family>(<Species>)/
```

### 3. 先跑一个物种

```bash
python3 -m pgci_preprocess run \
  --project-root /path/to/project \
  --species <show_id-or-abbreviation>
```

常用参数：

| 参数 | 默认值 | 作用 |
| --- | ---: | --- |
| `--min-length-bp-per-sequence` | `10000000` | 长度严格大于该值时保留 |
| `--min-genes-per-sequence` | `500` | 代表基因数严格大于该值时保留 |
| `--coverage` | `0.90` | `wgdi_ready=yes` 的最低基因保留率 |
| `--max-sequences` | `200` | 每个物种最多保留的序列数 |
| `--sequence-mode` | `chromosomes` | `chromosomes`、`adaptive` 或 `from-map` |
| `--min-genes-per-chromosome` | `100` | 最终染色体基因数下限 |
| `--exclude-scaffolds` | 关闭 | 额外剔除 scaffold/contig 级序列 |

基因数下限设为 `0` 只在明确审计过碎片化组装时使用。此时长度未达标的序列仍可能
仅凭“有至少一个基因”进入，属于有意放宽，不应成为批量默认。

`--exclude-scaffolds` 优先采用注释证据：region 带 `chromosome=` 或
`genome=chromosome` 时才视为染色体级；明确的染色体标记会覆盖名字里的
`scaffold`。如果整份组装完全没有染色体标记，则不会凭猜测删空。

### 4. 需要完整 CDS 时

```bash
python3 -m pgci_preprocess run \
  --project-root /path/to/project \
  --species <code> \
  --require-complete-cds
```

默认允许可翻译的 5' 部分模型，因为共线性分析通常仍可使用。WGD/Ks 通常更适合
开启完整模型闸门。拒绝原因分别记录为 `cds_missing_start_codon` 和
`cds_missing_stop_codon`。

### 5. 确认染色体并验收

```bash
python3 -m pgci_preprocess chromosomes --species <code>

python3 -m pgci_preprocess adjudicate \
  --species <code> \
  --confirmed-n <N> \
  --decision accept \
  --reviewer "<reviewer>" \
  --rationale "<karyotype-or-paper evidence>"

python3 -m pgci_preprocess validate --require-adjudication
python3 -m pgci_preprocess check-names
python3 -m pgci_preprocess audit
```

人工裁决绑定当前 QC 版本、SHA-256 和染色体数。重跑后旧裁决会失效，必须重新确认。

## 四件套输出

默认布局：

```text
wgdi_input/<Abbr>/
├── <Abbr>.pep
├── <Abbr>.cds
├── <Abbr>.new.gff
└── <Abbr>.lens
```

同目录还保留可审计信息：

```text
gene_map.tsv
chr_map.tsv
chromosome_map.tsv
removed_list.tsv
qc.json
qc_record.md
```

`.new.gff` 是七列简化 GFF，不是普通九列 GFF3：

```text
sequence_id  gene_id  start  end  strand  order  source_gene_id
```

`.lens` 为：

```text
sequence_id  sequence_length_bp  representative_gene_count
```

四个核心文件必须成组使用。过滤后的 GFF 不能与未过滤的 CDS/PEP 混搭。

## 两个可选提取后端

内置 Python 提取器始终可用，并且是默认后端。`gffread` 是独立的第二通道。

```bash
python3 -m pgci_preprocess prepare \
  --project-root /path/to/project \
  --source-status resources/source_status.tsv \
  --extract-backend auto
```

后端语义：

| 值 | 行为 |
| --- | --- |
| `auto` | 先运行内置提取器，失败后尝试 gffread |
| `python` | 只使用内置提取器 |
| `gffread` | 只使用 gffread |

gffread 输出必须通过两道闸门：

1. 至少 95% 的 FASTA 记录能映射回注释中的蛋白 ID；
2. 至少 95% 的 CDS 长度为 3 的倍数，并与输出蛋白翻译一致。

任一闸门失败都会拒绝该后端，避免把错误阅读框静默写入四件套。

独立的注释格式转换：

```bash
python3 -m pgci_preprocess gffread-format \
  --input annotation.gff3 --output annotation.gtf --target gtf

python3 -m pgci_preprocess gffread-format \
  --input annotation.gff3 --output annotation.bed --target bed
```

## 内容决定类型，后缀只是提示

发布方常把真实注释命名为 `Genemodel_1.gff3.txt`。仅按后缀搜索会漏掉整个注释，
随后悄悄退回到质量较差的备用文件。

先扫描：

```bash
python3 -m pgci_preprocess misnamed-data --root /path/to/data
```

只修复能够明确判断为“后追加后缀”的文件：

```bash
python3 -m pgci_preprocess misnamed-data --root /path/to/data --fix
```

发布方原始文件名无法安全推断时只报告，不自动改名。

## 批量运行

准备阶段、预处理和验证可以串成一条命令：

```bash
python3 -m pgci_preprocess batch \
  --project-root /path/to/project \
  --source-status resources/source_status.tsv \
  --expected-count 20 \
  --extract-backend auto \
  --sequence-mode chromosomes
```

批量策略：

- 先跑一个代表物种。
- 使用 `from-map` 时，不同物种可以分别选择严格或自适应模式。
- 多个进程不要同时写同一个汇总或索引文件。
- 发布前使用默认 SHA-256 校验，不用 `--skip-hashes` 代替正式验收。

## DIAMOND、WGDI 和可选 Ks

```bash
cd /path/to/plant-wgdi-preprocess/pipeline
bash run_homology.sh
bash 2gen_wgdi_conf.sh all
bash 3run_wgdi.sh
```

结果：

```text
wgdi_input/blast/<A>_pep/<A>_<B>.blast
wgdi_output/results/<pair>.png
wgdi_output/results/<pair>.icl
```

启用 Ks：

```bash
WGDI_KS=true bash 2gen_wgdi_conf.sh all
WGDI_KS=true bash 3run_wgdi.sh
```

Windows 总控：

```powershell
powershell -ExecutionPolicy Bypass `
  -File <skill>\pipeline\run_all_pipeline.ps1

powershell -ExecutionPolicy Bypass `
  -File <skill>\pipeline\run_all_pipeline.ps1 -WithKs
```

## 图中物种名

点图轴标签使用拉丁名加属名缩写：

```text
Oryza sativa  →  O. sativa
```

WGDI 的坐标轴样式负责斜体。BLAST、ICL、Ks 等文件名继续使用物种缩写，避免改变
已有目录名和下游脚本。查不到拉丁名时退回缩写，绝不生成空标签。

## 验证

```bash
cd pipeline/code
python -m pytest -q
python -m ruff check src tests tools ../discover.py
python -m mypy src
python -m compileall -q src tools ../discover.py
```

最低发布门禁：

- 核心四件套非空，文件集合和扩展名正确；
- GFF 七列，坐标、排序和 strand 合法；
- GFF、CDS、PEP 的基因 ID 集合一致；
- lens 长度和基因数与 GFF 一致；
- 文件 SHA-256 与 manifest 一致；
- `wgdi_ready` 满足要求的覆盖率；
- 人工染色体裁决与当前 QC 指纹一致。

## 项目结构

```text
<PROJECT_ROOT>/
├── data/
│   └── <show_id>_<Order>_<Family>(<Species>)/
├── metadata/                    # resources/ 的兼容别名
│   ├── download_inventory.tsv
│   ├── sequence_mode.tsv
│   ├── species_map.tsv
│   └── adjudications/
├── wgdi_input/
│   ├── <Abbr>/                  # 四件套与 QC
│   ├── blast/                   # DIAMOND 数据库和结果
│   └── config/                  # 扁平比较配置
└── wgdi_output/
    ├── results/
    ├── logs/
    └── state/
```

## 故障排查

| 现象 | 优先检查 |
| --- | --- |
| `no_chromosome_sequences` | 是否确实为碎片化组装；确认后使用 `--sequence-mode adaptive` |
| `wgdi_ready=marginal/no` | 查看 QC 的保留率、被剔除序列和 `--coverage` |
| 大量基因因阅读框被拒绝 | 检查 CDS 是否与 GFF 同一组装；尝试 `toolchain` 和 `gffread` 闸门 |
| 文件明明存在却未被发现 | 运行 `misnamed-data`，确认内容而非后缀 |
| gffread 找不到 | 运行 `toolchain --json`；检查 `GFFREAD`、conda 环境或 WSL |
| 命令 import 到旧版本 | 从 `pipeline/code` 执行，或显式设置 `PYTHONPATH="$PWD/src"` |

## 文档

- [Agent 执行规则](SKILL.md)
- [快速上手](pipeline/QUICKSTART.md)
- [实验室流程映射](pipeline/code/docs/WORKFLOW.md)
- [数据校验说明](pipeline/code/docs/data-validation.md)
- [发布验证](pipeline/VALIDATION.md)
- [变更记录](CHANGELOG.md)

## 授权

见 [LICENSE](LICENSE) 和 [THIRD_PARTY_NOTICES.md](pipeline/THIRD_PARTY_NOTICES.md)。
