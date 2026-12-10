# Plant Genome WGDI Pipeline

一个用于植物比较基因组学的 Codex Skill：从原始注释和序列出发，完成文件审计、
注释规范化、代表转录本选择、WGDI 四件套生成、DIAMOND 自比对、点图、共线性块
和可选 Ks 分析。

技能入口是 [`SKILL.md`](SKILL.md)。这个仓库根目录本身就是可安装 skill，不是
包含多个技能的集合仓库。

## 适用任务

使用本 skill 处理：

- 整理 NCBI 或实验室下载的 GFF/GFF3、GTF、GBFF、genome、CDS 和蛋白 FASTA。
- 识别文件角色、同套组装配对、压缩格式和误导性后缀。
- 生成可追溯的一基因一代表转录本 WGDI 输入。
- 批量筛选染色体级序列并记录排除原因。
- 验证四件套格式、ID、坐标、lens、QC 和文件完整性。
- 运行物种内 DIAMOND、WGDI 点图、共线性块和可选 Ks。
- 复用已有有效结果，或对失败项目进行断点续跑和审计。

不用于：

- 仅凭共线性结果直接给出 WGD 生物学结论。
- 代替 BUSCO、组装质量、污染或注释正确性检查。
- 在没有任何证据时猜测染色体数、物种关系或加倍节点。

当前自动化测试覆盖的稳定主线是：

```text
输入审计 → 四件套预处理 → 物种内 DIAMOND → 点图/共线/Ks
```

`compat/` 中的旧编号脚本和物种间多阶段总控用于历史项目兼容，不属于当前稳定
主线承诺；迁移旧项目时应先检查其路径约定。

## 处理链

```text
原始下载
  → 输入审计与角色识别
  → 注释规范化
  → CDS/PEP 一致性检查
  → 代表转录本选择
  → 序列过滤与 WGDI 四件套
  → QC / 映射 / 排除记录
  → DIAMOND 同源比对
  → WGDI 点图与共线性
  → 可选 Ks 与峰值拟合
```

## 能处理的数据

| 类型 | 支持范围 |
| --- | --- |
| 注释 | GFF3、GFF、GTF、GBFF/GenBank、简化 GFF、gene-span、gene-CDS 直接结构 |
| 序列 | genome FASTA、CDS FASTA、蛋白 FASTA |
| 压缩 | gzip、bzip2、xz；实际类型按内容识别 |
| 文件角色 | 文件名、FASTA 内容和注释内容共同判断 |
| 误导后缀 | `.gff3.txt`、数据文件使用 `.md` 等异常名称 |
| 批次来源 | 实验室总表、下载目录、已有四件套、单物种或指定物种集合 |

文件后缀只作为提示。无法唯一判断角色或组装版本时，流程应停止并要求明确输入，
不能混拼两套注释和序列。

## 实验室目录约定

主要脚本通过标记目录定位实验根：

```text
D:\lab-task\
├── 01_data/
├── 02_processed_data/
├── 03_code/                 # 本 skill / 代码工作副本
├── 04_wgdi/
├── 05_文献/
└── 06_reports/
```

识别依据是 `01_data` 和 `02_processed_data` 同时存在，不按固定父级层数猜测。

作为 Codex 全局 skill 使用，同时还要让脚本位于实验根下时，推荐使用目录联接：

```powershell
# 已有实验室工作副本时
New-Item -ItemType Junction `
  -Path "$HOME\.codex\skills\plant-genome-wgdi-pipeline" `
  -Target "D:\lab-task\03_code"
```

如果只把 skill 放在 `$HOME\.codex\skills`，脚本无法从该位置向上找到
`01_data` 和 `02_processed_data`。实验室部署应保留 `03_code` 工作副本或联接。

## 安装

要求 Python 3.11 或更高版本。

```powershell
git clone `
  https://github.com/HXC-code/plant-genome-preprocess-skill.git `
  "$HOME\.codex\skills\plant-genome-wgdi-pipeline"

cd "$HOME\.codex\skills\plant-genome-wgdi-pipeline"
python -m pip install -e ".[gbff]"
```

普通 GFF/FASTA 处理只需标准库。GTF/GBFF 转换需要 Biopython。

## 调用方式

```text
Use $plant-genome-wgdi-pipeline to audit plant inputs, build validated WGDI bundles, and run synteny analysis.
```

也可以直接运行脚本。建议先在一个代表物种上试跑。

## 预处理

### 只审计，不写四件套

```powershell
python scripts\preprocess_complete_species.py
```

审计会报告：

- 物种状态；
- 能识别的 GFF/CDS/PEP/genome 角色；
- 缺少或不一致的输入；
- 已有四件套是否有效；
- 是否满足序列筛选和完整 CDS 要求。

### 生成或修复四件套

```powershell
python scripts\preprocess_complete_species.py --process
```

指定一个或几个物种：

```powershell
python scripts\preprocess_complete_species.py `
  --species 3168,3170 `
  --process
```

允许处理其他状态：

```powershell
python scripts\preprocess_complete_species.py `
  --status complete,not_public `
  --process
```

强制重做已有有效结果：

```powershell
python scripts\preprocess_complete_species.py `
  --species 3168 `
  --process `
  --rerun-all
```

### 名称和工具诊断

```powershell
python scripts\preprocess_complete_species.py --check-names
python scripts\preprocess_complete_species.py --tool-check
python -m pgci_preprocess toolchain --json
```

## 预处理规则

### 代表转录本

每个基因保留一个代表转录本，优先级为：

1. 蛋白长度最长；
2. 蛋白同长时 CDS 最长；
3. 再按稳定 transcript ID 和 protein ID 排序。

不使用文件出现顺序作为选择依据。

### CDS/PEP 一致性

- CDS 长度必须是 3 的倍数。
- 翻译结果必须与蛋白序列一致。
- 拒绝内部终止、空序列、非法字符和重复冲突 ID。
- GFF phase 参与拼接，5' 最前段的不完整密码子会被裁掉。
- 未知 strand 的 CDS 行计数后跳过，不中止整份注释。

需要完整模型时：

```powershell
python scripts\preprocess_complete_species.py `
  --process `
  --require-complete-cds
```

开启后只保留同时具有起始密码子和终止密码子的模型。

### 序列过滤

非细胞器序列满足任一条件才进入 WGDI：

- 序列长度严格大于 10,000,000 bp；
- 代表基因数严格大于 500。

细胞器始终排除。默认还会移除 scaffold/contig 级序列；明确确认组装和分析目标
允许时才使用：

```powershell
python scripts\preprocess_complete_species.py --process --allow-scaffolds
```

关键参数：

| 参数 | 默认值 | 含义 |
| --- | ---: | --- |
| `--min-length-bp-per-sequence` | `10000000` | 长度严格大于该值 |
| `--min-genes-per-sequence` | `500` | 代表基因数严格大于该值 |
| `--target-coverage` | `0.90` | `wgdi_ready=yes` 的最低基因保留率 |
| `--min-retention` | `0.50` | 新生成结果低于该比例时拒绝发布 |
| `--max-sequences` | `200` | 每个物种最多保留的序列数 |
| `--allow-low-gene-exceptions` | 关闭 | 仅对明确列出的低基因物种生成临时结果 |

## 四件套输出

```text
02_processed_data/<中文目>_<拉丁目>/<缩写>/
├── <缩写>.pep
├── <缩写>.cds
├── <缩写>.new.gff
├── <缩写>.lens
└── <缩写>.qc.json
```

四个核心文件必须成组使用：

```text
pep + cds + new.gff + lens
```

不能把过滤后的 GFF 与未过滤的 CDS/PEP 混搭。

### `.new.gff`

这是七列简化 GFF，不是标准九列 GFF3：

```text
sequence_id  gene_id  start  end  strand  order  source_gene_id
```

### `.lens`

```text
sequence_id  sequence_length_bp  representative_gene_count
```

第 2、3 列使下游可以重新执行相同的长度/基因数过滤。

## 可选 CDS/PEP 提取后端

默认使用内置 Python 提取器：

```powershell
python scripts\preprocess_complete_species.py `
  --process `
  --extract-backend python
```

可选值：

| 后端 | 行为 |
| --- | --- |
| `auto` | 先运行内置提取器，失败后尝试 gffread |
| `python` | 只使用内置提取器 |
| `gffread` | 只使用 gffread |

如果使用 gffread：

- 可在本机、conda 或 WSL 中查找；
- 压缩输入会先暂存为普通文件；
- FASTA 表头会从 transcript ID 重映射到 protein ID；
- 至少 95% 记录必须完成映射；
- 至少 95% CDS 必须长度合法并与输出蛋白翻译一致。

任一闸门失败都不能把结果写入四件套。

## 物种内 DIAMOND + 点图 + Ks

先查看处理计划：

```powershell
python scripts\run_wgd_parallel.py --dry-run
```

执行：

```powershell
python scripts\run_wgd_parallel.py `
  --stage all `
  --workers 4 `
  --threads 4 `
  --shards 4
```

常用筛选：

```powershell
# 只跑指定缩写
python scripts\run_wgd_parallel.py --stage dotplot --codes Ako,Aai

# 只跑指定目目录
python scripts\run_wgd_parallel.py --stage ks --orders 豆目_Fabales

# 只试跑前 3 个物种
python scripts\run_wgd_parallel.py --limit 3

# 忽略已有结果强制重做
python scripts\run_wgd_parallel.py --stage all --force
```

默认按 `resources/wgdi_scaffold_excluded.tsv` 排除 scaffold 级物种。
明确要一起处理时：

```powershell
python scripts\run_wgd_parallel.py --include-scaffolds
```

### 阶段

| 阶段 | 内容 |
| --- | --- |
| `dotplot` | DIAMOND 建库、自比对、`wgdi -d` |
| `ks` | `-icl`、分片 `-ks`、合并、`-bi`、串联过滤、`-kp`、`-pf` |
| `all` | 先点图，再运行 Ks |

### 输出

```text
04_wgdi/<中文目>_<拉丁目>/<缩写>/
├── <缩写>.png
├── <缩写>.ks
├── <缩写>.bi.csv
├── <缩写>.bi.tf.csv
├── <缩写>.kp.png
├── <缩写>.pf.png
└── <缩写>.ks_summary.tsv
```

工作目录：

```text
06_reports/wgdi_work/self/<中文目>_<拉丁目>/<缩写>/
```

已有合格结果默认跳过；`--force` 才会重做。

## 旧工作流兼容层

`compat/` 保留旧编号脚本、同源比对和 Windows 总控，用于查阅和迁移既有项目。
这些脚本依赖旧的目录连接和运行环境，并非当前测试覆盖的稳定入口。不要把它们
当作新项目模板；新项目应调用 `scripts/` 中的两个 Python 主线。

## 文件与目录结构

```text
plant-genome-preprocess-skill/
├── SKILL.md
├── agents/openai.yaml
├── src/pgci_preprocess/
├── scripts/
│   ├── preprocess_complete_species.py
│   ├── run_wgd_parallel.py
│   └── optional/
├── tools/
├── references/
├── resources/
├── bin/
├── compat/
├── docs/
└── tests/
```

- `src/`：唯一实现源。
- `scripts/`：稳定执行入口。
- `tools/`：配置生成、串联过滤和安装辅助。
- `compat/`：旧命令兼容层，不承载新功能。
- `resources/`：物种缩写、格式例外和 scaffold 排除清单。
- `vendor/`：本机 WGDI 副本，不进入 Git。

## 外部工具

| 功能 | 工具 | 必要性 |
| --- | --- | --- |
| 预处理 | Python 3.11+ | 必需 |
| GTF/GBFF | Biopython | 对应格式时必需 |
| CDS/PEP 备用提取 | gffread | 可选 |
| 同源比对 | DIAMOND 或 BLAST+ | 下游阶段必需 |
| WGDI | `wgdi==0.75` | 下游阶段必需 |
| Ks | MUSCLE、PAML `yn00`、Perl、PAL2NAL v14 | 仅 Ks 时必需 |

## 验证

```powershell
python -m pytest -q
python -m ruff check src tests scripts tools
python -m mypy src --ignore-missing-imports
python -m compileall -q src tools scripts
```

结构验收包括：

- GFF 七列；
- GFF/CDS/PEP ID 一致；
- lens 的序列、长度和基因数一致；
- 坐标、strand 和 order 合法；
- 细胞器和不合格序列已排除；
- 四件套非空且来自同一套组装。

验证不证明组装完整性、注释正确性、BUSCO 完整性或具体 WGD 结论，这些仍需独立
生物学 QC 和文献判断。

## 常见问题

| 现象 | 优先检查 |
| --- | --- |
| 找不到实验根 | 是否同时存在 `01_data` 和 `02_processed_data` |
| 找不到输入角色 | 使用 `--check-names`，检查是否混入多套组装 |
| 大量基因被剔除 | 检查 CDS/PEP 一致性、phase、strand 和 reading frame |
| `wgdi_ready` 为 marginal/no | 查看保留率、过滤阈值和被排除序列 |
| 没有生成点图 | 查看 scaffold 清单、DIAMOND/WGDI 工具和 `--dry-run` 输出 |
| Ks 产物不完整 | 检查 MUSCLE、PAML、Perl、PAL2NAL 和分片日志 |

## 参考文档

- [Agent 执行入口](SKILL.md)
- [完整工作流](references/workflow.md)
- [WGDI 输入契约](references/wgdi-input-contract.md)
- [验证规则](references/validation-rules.md)
- [架构说明](docs/ARCHITECTURE.md)
- [旧布局迁移](docs/MIGRATION.md)
- [验证与交付边界](VALIDATION.md)
