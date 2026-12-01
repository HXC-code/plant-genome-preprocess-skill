# 植物基因组预处理 Skill：本地版升级对比与 AI 升级提示词

整理日期：2026-12-01  
对比对象：

- GitHub 当前版：`HXC-code/plant-genome-preprocess-skill`，`main` 分支，核心版本 3.8.0。
- 本地版：`D:\lab-task\03_code`，核心代码版本字符串为 3.5.5，但包含在 3.5.5 之后继续增加的实验室批处理与审计改动。

使用方式：把本文件全文交给老师使用的 AI，并要求它在目标 Skill 仓库中按“提示词正文”执行升级。升级前应先备份或建立独立分支。

---

## 一、先给老师的结论

本地版不是 GitHub 3.8.0 的完整超集。它是一条基于较早核心代码继续开发的实验室落地分支，主要补齐了真实批次中的数据源发现、缺失物种补齐、硬筛选、低保留率拦截、来源审计和第 5–6 步分析脚本；但 GitHub 3.8.0 已有的一些能力在本地版中没有保留，不能直接用本地文件整体覆盖远端。

最可靠的升级方式是“行为合并”：

1. 保留 GitHub 3.8.0 的跨机器扫描、严格染色体/adaptive 模式、人工裁决、路径迁移、产物裁剪、完整 DIAMOND/WGDI 链和 259 项测试基础。
2. 合入本地版新增的蛋白优先代表转录本规则、长度/基因数硬筛选、四件套最小输出、来源清单审计和总表批量补齐器。
3. 把本地实验室专用路径、工作簿、物种覆盖名单、例外名单改成显式配置或示例，不直接写进通用 Skill。
4. 合并后统一版本号并重新生成 Skill 包镜像，不能继续同时保留 3.5.5 与 3.8.0 两个相互冲突的“真值”。

### 能力对比

| 方面 | GitHub 3.8.0 | 本地版 | 合并建议 |
| --- | --- | --- | --- |
| 版本与作用域 | 3.8.0；覆盖第 1–4 步，Ks 可选 | 代码标识 3.5.5；Skill 包明确止于 WGDI 输入 | 以 3.8.0 为主干，将本地规则作为升级补丁；合并后统一版本 |
| 跨机器路径 | `discover`、机器路径指针、`metadata/`、`wgdi_input/`、`wgdi_output/` | 固定 `D:\lab-task`、`01_data`、`02_processed_data` | 保留远端跨机器能力；本地布局做成 lab profile 或示例 |
| 主序列策略 | 严格染色体模式 + 人工确认后的 adaptive；可按 `from-map` 运行 | 非细胞器序列必须满足“长度 > 10 Mb 或代表基因数 > 500”的严格 OR 规则 | 合并为“远端模式门禁 + 本地硬阈值”两个同时生效的门槛 |
| 代表转录本 | 最长 CDS 优先，再按稳定转录本 ID | 最长蛋白优先，蛋白等长再比 CDS，最后稳定 ID | 采用本地实验规则，作为可配置策略并更新测试与文档 |
| 默认输出 | 四件套加追溯/QC；可用 `prune` 瘦身 | 默认只写四件套，审计文件需 `--write-reports` | 保留远端审计能力，但将“只写四件套”设为本地 profile 默认 |
| 来源冻结审计 | 3.8.0 明确移除了 `source-manifest` 和全局哈希清单 | 新增 role-level `source-manifest build/verify`，含来源重映射和显式修复表 | 作为可选审计模块重新加入，不恢复所有旧的全局哈希依赖 |
| 批次补齐 | 有 `prepare`、`batch`、严格计数与 fail-closed | 新增从 Excel 总表读取 complete 物种并补齐缺失/失效四件套的总控器 | 将总表读取抽象为配置；保留逐物种失败隔离和汇总 JSON |
| 原始格式派生 | 支持 GTF、GBFF、genome + GFF 等 | 总控器增加多候选自动配对、GBFF 优先、genome + GFF 回退，最多试 6 组 | 合入通用候选路由逻辑；物种特例移入配置 |
| 低质量批次处理 | 有 readiness 和人工裁决 | 新增最低保留率闸门、低基因例外、按设计排除和批次退出码规则 | 合入，但避免与远端 adjudication 重复表达同一决定 |
| 下游 | 完整 DIAMOND/BLAST + WGDI + Ks 分支 | 额外提供第 5–6 步系统树、文献树比较、重复事件证据表 | 保留远端第 1–4 步，作为 `extra_stages/tree` 合入第 5–6 步 |
| 验证 | 远端文档记录 259 项测试 | 本地主程序本次实测 201 项通过 | 以合并后全量测试和真实/合成 smoke 为准 |

---

## 二、本地版具体完成了什么

### 1. 新增“complete 物种批量补齐器”

入口：`preprocess_complete_species.py`

主要行为：

- 从 Excel 总表读取 `当前状态=complete` 的物种，不再依赖手工逐个输入 `show_id`。
- 默认只审计，不写文件；只有加 `--process` 才生成四件套。
- 已存在且结构有效的四件套直接跳过。
- 缺失或结构无效的物种自动重建；不再要求额外加 `--rerun-all` 才能修复坏结果。
- `--rerun-all` 用于强制替换已经有效的四件套，汇总时记入 `replaced_existing`。
- 单个物种转换失败时记入 `pending` 并继续处理后续物种，不会让整批 149 个物种中断。
- 输出结构化 JSON 汇总，包括有效数、未完成数、坏结果、被替换结果、截断结果、低基因例外和按设计排除。

### 2. 新增多路线数据源发现

数据源优先级为：

1. 显式的物种来源覆盖表；
2. 物种目录中的 `*.manifest.tsv`；
3. 按 assembly accession 前缀归组的 GFF/CDS/PEP；
4. 现有 bundle 自动识别；
5. GBFF/GenBank 一体文件转换；
6. genome FASTA + 带 CDS 行的 GFF 派生。

补充细节：

- 多套 GFF/genome 会按 accession、文件名和内容关系排序尝试，最多尝试 6 组。
- GBFF 转换出的 region 行使用 LOCUS 真实长度，因此 lens 长度不依赖另行提取 genome。
- genome + GFF 只接受真正带 CDS 行的 GFF；`simplified5` 和 `gene_span` 不会用于拼接 CDS。
- 无法派生的文件明确打印 `[DERIVE-FAIL]`，不会静默猜测或伪造注释。
- 原始目录只读；GTF、GBFF 和派生结果进入临时目录，完成后清理。

### 3. 代表转录本规则改变

本地规则：

1. 蛋白最长；
2. 蛋白等长时 CDS 最长；
3. 仍相同时按 transcript ID、protein ID 的稳定字典序确定。

这与远端 3.8.0 的“CDS 最长优先”存在直接行为差异。此规则会影响每个基因保留哪条转录本，属于科学定义变化，必须在 Skill、README、测试和 QC 说明中明确写出，不能只改代码。

### 4. 主序列筛选改为硬阈值

本地规则：

- 只考虑有代表基因的非细胞器序列。
- 序列长度严格大于 `--min-length-bp-per-sequence`，默认 10,000,000 bp；
- 或代表基因数严格大于 `--min-genes-per-sequence`，默认 500；
- 两个条件是 OR，且都是严格大于，不是大于等于。
- primary chromosome 标记和覆盖率回填不得重新带回同时低于两个阈值的序列。
- 细胞器无论长度和基因数一律排除。
- 合格序列超过 `--max-sequences` 时，按基因数降序保留，并报告 `eligible_sequences` 和 `truncated=true`。

本地同时把 `--coverage` 变成真正的 readiness 门槛：

- `yes`：保留率不低于目标值，且未因序列上限截断；
- `marginal`：保留率至少 `min(0.5, target_coverage)`；
- `no`：低于上述阈值。

### 5. 新增最低保留率验收闸门

`--min-retention` 默认 0.5：

- 新生成的四件套如果基因保留率低于门槛，文件可以留在磁盘，但该物种不进入成功列表，而是进入 `pending`。
- 打印 `[LOW-RETENTION]`，避免“文件存在”被误当作可分析结果。
- `--allow-low-gene-exceptions` 只对代码或配置中明确列出的碎片化组装生效。
- 被标记为 `excluded_by_design` 的物种不算批次失败，退出码仍可为 0；其他意外 pending 才返回非零。

### 6. 默认输出收敛为四件套

本地批处理主路径设置 `write_reports=False`，只写：

```text
<Abbr>.pep
<Abbr>.cds
<Abbr>.new.gff
<Abbr>.lens
```

需要审计时才显式启用 reports。不要把默认输出改成远端 3.8.0 的完整 QC/映射层；但也不要删除远端已有的 `--write-reports`、`--keep-all` 和 `prune` 能力。

### 7. 新增 role-level 来源清单

入口：

```bash
python -m pgci_preprocess source-manifest build ...
python -m pgci_preprocess source-manifest verify ...
```

能力：

- 对每个物种的 `gff`、`cds`、`pep`、可选 `genome` 各生成一行来源记录。
- 记录路径、来源根、字节数、SHA-256、压缩类型、内容格式、转换链、转换器和版本。
- 输出确定性 TSV，并生成同名 `.sha256` sidecar。
- 原记录路径失效时，只接受大小和 SHA-256 都匹配的重映射。
- 原文件不可用时，可以从显式 repair TSV 使用有证据的 remap 或原始文件替换。
- `verify` 重新校验清单内容哈希及每个引用文件。
- `genome` 缺失可标记 `OMITTED_OPTIONAL`；必需的 GFF/CDS/PEP 缺失则 fail closed。

这是对本地可追溯性的重要增强，但远端 3.8.0 曾有意删除旧的全局哈希清单。因此应作为“可选来源冻结模块”合入，不要恢复旧的全局 manifest 强依赖。

### 8. 新增第 5–6 步扩展

目录：`pipeline/extra_stages/tree`

包含：

- OrthoFinder 单拷贝同源基因；
- MAFFT、trimAl、IQ-TREE 和 FastTree；
- 超矩阵、分区文件和 OG 覆盖度；
- 自己的树与已发表树比较：nRF、三元组一致性、姐妹群差异和 tanglegram；
- WGDI Ks/共线性与树节点映射；
- 节点级重复事件证据表、注释树和 Ks 分组图。

该扩展严格区分“证据表”和“生物学结论”，不能自动宣称某个节点一定发生 WGD。

### 9. Skill 包文档结构改善

本地新增了可安装的 `plant-genome-wgdi-preprocess` 包：

- 简短入口 `SKILL.md`；
- `references/workflow.md`；
- `references/wgdi-input-contract.md`；
- `references/validation-rules.md`；
- `references/pdf-to-pipeline-mapping.md`；
- 可执行脚本和测试镜像；
- `agents/openai.yaml`。

其优点是入口短、边界明确、按需读取参考文件。合并时应保留这种渐进披露结构，但以 3.8.0 的完整流程为范围，不能沿用本地包“止于四件套”的旧边界而不说明。

### 10. 本地实测结果

2026-12-01 在 `D:\lab-task\03_code\pipeline\code` 运行：

```text
Python 3.13.9
201 passed, 2 warnings
```

另外，Skill 结构校验返回 `Skill is valid!`。

本地 Skill 包若单独复制到包根目录直接运行全套测试，会因为测试按仓库中的 `pipeline/` 上下文寻找脚本、资源和 vendor 而失败；这是打包上下文问题，不代表主程序 201 项测试失败。

---

## 三、不能直接覆盖的部分

以下内容属于本地机器或当前 207 物种项目，不应原样进入通用 Skill：

- `D:\lab-task\01_data`、`D:\lab-task\02_processed_data` 等绝对路径；
- Excel 文件名、工作表名、`当前状态`、`物种`、`候选 accession` 等固定列名；
- `SOURCE_OVERRIDES` 中的具体物种文件组合；
- `LOW_GENE_THRESHOLD_EXCEPTIONS` 和 `BELOW_THRESHOLD_EXCLUSIONS` 中的具体物种；
- `pipeline/.wgdi_python` 中的本机解释器路径；
- 已生成的 `species_map.tsv`、`skipped_species.txt`、index、manifest 和验证回执；
- `pipeline/vendor/_Bio_py311_unused` 等明确未使用的大体量依赖；
- `__pycache__`、`.pytest_cache`、`.pyc`；
- `auxiliary_scripts/work` 中针对 OhEN、Sfla 等物种的一次性调查脚本。

`auxiliary_scripts` 可以作为“问题排查案例”保留，但不应成为主流程依赖。

---

## 四、给老师 AI 的升级提示词正文

将以下全部内容作为 AI 任务提示词。目标仓库和当前 Skill 应一并提供给 AI。

```text
你正在升级一个已有的植物基因组预处理 Skill。请修改目标仓库，而不是只给建议。

一、背景事实

目标仓库的当前主线版本是 3.8.0，已经具备：
- 第 1–4 步流程：数据整理、WGDI 四件套、DIAMOND/BLAST、WGDI 点图和共线性；
- discover、跨机器路径、metadata/wgdi_input/wgdi_output 布局；
- 严格染色体模式、人工确认后的 adaptive 模式；
- adjudication、readiness、migrate-layout、prune；
- 完整测试和发布记录。

用户本地分支的代码版本字符串是 3.5.5，但继续增加了以下实验室补丁：
- complete 物种总表批量补齐；
- 代表转录本改为蛋白长度优先；
- 长度 > 10 Mb 或代表基因数 > 500 的非细胞器硬筛选；
- 默认只写四件套，reports 显式开启；
- role-level source manifest；
- 第 5–6 步系统树和重复事件证据脚本。

严禁把本地版整体覆盖目标仓库。请做行为合并：保留目标仓库 3.8.0 及以上版本的新能力，再把下述本地改动移植进去。若目标代码在 3.5.5 与 3.8.0 之间已重构，请按现有架构实现，不要机械复制旧文件。

二、总体目标

交付一个仍可跨机器安装、运行、测试的升级版 Skill：
1. 保留原有第 1–4 步和所有安全门禁；
2. 合入本地实验室规则；
3. 将实验室专用路径、工作簿和物种名单改为配置或示例；
4. 更新 SKILL.md、README、CHANGELOG、版本号、测试和发布镜像；
5. 不得删除用户未要求删除的已有功能。

三、必须合入的行为

1. 代表转录本选择

每个基因按以下稳定顺序选择一个代表转录本：
- 蛋白长度降序；
- 蛋白等长时 CDS 长度降序；
- 仍相同时 transcript ID 升序；
- 再相同时 protein ID 升序。

要求：
- 不得依赖文件顺序或任意排序；
- 更新函数 docstring、SKILL.md、README、QC 字段说明和测试；
- 增加一个专门测试，覆盖“蛋白更长但 CDS 更短”的候选，确认最终选择蛋白更长的转录本；
- 若原实现提供 CDS 优先模式，可以保留为显式兼容选项，但实验室默认必须是上述蛋白优先规则。

2. 非细胞器主序列硬筛选

只考虑至少有一个代表基因的非细胞器序列。序列进入 WGDI 候选集必须满足：

- 长度严格大于 min_length_bp，默认 10,000,000；或
- 代表基因数严格大于 min_genes，默认 500。

这是严格 OR，不是 AND，也不是大于等于。

要求：
- primary chromosome 标记不能重新带回不满足 OR 的序列；
- 覆盖率回填不能重新带回不满足 OR 的序列；
- 细胞器无论多大都排除；
- 若保留目标仓库的 sequence_mode，则先应用其模式门禁，再应用 OR 硬筛选；
- chromosomes 模式仍只接受有染色体证据的序列；
- adaptive 模式可放宽“必须是 primary”的要求，但不能放宽上述 OR 阈值；
- 当候选超过 max_sequences，按代表基因数从高到低截取；
- QC 报告 eligible_sequences，并用 truncated=true 表示发生了截断；
- 新增边界测试：长度等于 10,000,000 且基因数等于 500 的序列必须被排除；仅略高或基因数略高时按 OR 规则保留。

3. readiness 与最低保留率

保留率定义为：
进入 WGDI 集的代表基因数 / 全部非细胞器代表基因数。

readiness：
- yes：保留率 >= target_coverage，默认 0.90，且没有发生 max_sequences 截断；
- marginal：保留率 >= min(0.5, target_coverage)；
- no：低于上述阈值。

另加批次验收闸门 min_retention，默认 0.5：
- 新生成结果低于该值时，文件可以保留，但不得计为成功；
- 输出机器可读原因和 [LOW-RETENTION] 日志；
- 只有明确配置的碎片化物种例外可以豁免；
- 例外必须逐物种、带理由、可审计，不能成为全局放宽。

4. 默认最小输出

实验室 profile 默认只写四件套：
- <Abbr>.pep
- <Abbr>.cds
- <Abbr>.new.gff
- <Abbr>.lens

不要删除已有 --write-reports、--keep-all、prune 等能力。
将“最小输出”做成 profile 默认或参数默认，而不是删除审计代码。

5. complete 物种总表补齐器

新增一个独立、可配置的批处理入口，建议命名为 batch-reconcile 或
preprocess_complete_species。

输入抽象：
- 状态表路径；
- 工作表名；
- show_id 列；
- 状态列和 complete 值；
- 物种名列；
- 候选 accession 列；
- 原始数据根；
- 输出根；
- 物种缩写表。

不要硬编码用户的 Excel 文件名、工作表名或 D:\lab-task。
可以提供 D:\lab-task 为示例 profile，但默认必须通过参数或配置文件指定。

运行语义：
- 默认 dry-run/audit，不写输出；
- --process 才生成；
- 已存在且通过四件套结构校验的物种跳过；
- 缺失或结构无效的物种重建；
- --rerun-all 才强制替换有效结果；
- 单物种失败进入 pending，并继续后续物种；
- 输出 JSON 汇总：complete_selected、valid_after_run、not_done、
  invalid_existing、replaced_existing、truncated、threshold_exceptions、
  excluded_by_design、pending；
- 仅有 documented excluded_by_design 的物种时退出 0；
- 存在其他意外 pending 时退出非 0。

6. 数据源发现与派生顺序

通用逻辑应按以下优先级：
1. 显式 species override；
2. species manifest；
3. 同 accession 的 GFF/CDS/PEP 组；
4. 已存在可识别 bundle；
5. GBFF/GenBank 一体文件转换；
6. genome FASTA + 带 CDS 行的 GFF 派生。

要求：
- 优先选择属于同一 assembly 的组合；
- 多候选时使用确定性的内容/名称/accession 评分；
- 最多尝试固定数量的候选组合，并把每次失败原因收集到日志；
- GBFF 转换必须保留 LOCUS 真实序列长度；
- genome + GFF 派生必须按转录方向拼接、处理 5' phase 并翻译核对；
- simplified5、gene_span 等没有 CDS 行的格式不能用于 genome + GFF 派生；
- 无法派生时只将该物种标为 pending，不得伪造 GFF、CDS 或 PEP；
- 不修改原始数据目录。

7. role-level source manifest

新增可选 source-manifest build/verify 子命令。目标仓库若已在更高版本删除该命令，不要恢复旧全局哈希门禁，而是按以下规格重新加入为可选审计模块：

- 每个物种每个 role 一行：gff、cds、pep、genome；
- 字段至少包括 code、show_id、species、order、family、
  assembly_accession、role、source_path、source_origin、bytes、sha256、
  compression、content_format、integrity、conversion_required、converter、
  converter_version、conversion_chain、provenance_note、status；
- 输出确定性 TSV 和 .sha256 sidecar；
- 路径失效时，只接受字节数和 SHA-256 都匹配的重映射；
- 修复必须由显式 repair TSV 驱动，包含 action、new_path、
  expected_sha256、evidence、note；
- 支持 remap 与 replace_with_original；
- verify 检查清单内容哈希、文件存在、大小和 SHA-256；
- genome 缺失允许 OMITTED_OPTIONAL；
- 必需 role 缺失、格式错误或哈希不符必须 fail closed；
- 不得修改原始文件。

8. 第 5–6 步扩展

如果目标仓库尚未包含第 5–6 步，请增加 optional extra stage，同时明确它不属于核心第 1–4 步：

- OrthoFinder 单拷贝直系同源；
- MAFFT、trimAl、IQ-TREE、FastTree；
- 超矩阵、partition 和 OG occupancy；
- 自有树与已发表树比较：nRF、三元组一致性、姐妹群差异、tanglegram；
- WGDI Ks/共线性映射到树节点；
- node_duplication_evidence.tsv、带注释 Newick、按节点 Ks 图；
- 输出只能是证据和人工核查清单，不能自动下 WGD 结论。

清理所有示例中的用户绝对路径。工具路径必须通过参数、环境变量、PATH 或 doctor 检查解析。

四、合并策略与禁止项

禁止：
- 不要直接复制整个本地 pipeline 覆盖目标 pipeline；
- 不要删除 discover、sequence_mode、adjudication、migrate-layout、prune、
  DIAMOND/BLAST、WGDI/Ks 等 3.8.0 已有能力；
- 不要把具体物种覆盖名单当作通用默认；
- 不要把 D:\lab-task 或个人 Excel 路径写死；
- 不要让默认运行生成大量审计快照；
- 不要把 wgdi_ready=yes 解释为组装完整或 WGD 结论可信；
- 不要提交 __pycache__、.pytest_cache、.pyc、本机环境指针或未使用的 vendor；
- 不要在未运行测试时宣称升级成功。

五、文件级实施建议

请先检查目标仓库的实际结构，再按语义映射：

- 代表转录本：selection.py 或等价的 choose_representative 函数；
- 序列筛选：selection.py、pipeline.py、models.py、validate.py、reports.py；
- CLI 参数：cli.py；
- 批处理：batch.py、batch_prepare.py 或新增独立 reconcile 模块；
- 来源清单：新增 source_manifest.py，并在 cli.py 注册；
- 默认输出：PipelineOptions、run 命令和 profile 配置；
- Skill 说明：SKILL.md；
- 用户说明：README.md、QUICKSTART.md；
- 变更记录：CHANGELOG.md；
- 版本：version.py 与 pyproject.toml 必须一致；
- Skill 发布镜像：重新同步 scripts/references/tests，不得手改漂移副本。

如果目标仓库有 sync_skill_package.py 或 build_release_package.py，必须使用它们重新生成镜像。

六、文档更新要求

更新后必须明确写出：
- 代表转录本蛋白优先规则；
- 10 Mb/500 基因严格 OR 规则及边界；
- sequence_mode 与本地硬筛选的先后关系；
- target_coverage、min_retention、max_sequences 的区别；
- 默认四件套输出和可选 reports；
- complete 总表补齐器的 dry-run、process、rerun-all 语义；
- source-manifest 是可选来源冻结，不是每次运行的强制依赖；
- 第 5–6 步是可选扩展，不产生自动 WGD 结论；
- 已知限制和人工复核边界。

七、验收测试

至少增加或更新以下测试，并在最终报告中逐项给出结果：

1. 蛋白更长但 CDS 更短时选择蛋白更长的转录本；
2. 蛋白和 CDS 都相同，按 transcript ID、protein ID 稳定决策；
3. 长度恰好 10,000,000 且基因数恰好 500 的序列被排除；
4. 长度超过 10 Mb 或基因数超过 500 任一满足时可保留；
5. 细胞器不因通过阈值而保留；
6. max_sequences 截断、eligible_sequences 和 truncated 字段正确；
7. readiness 在 target_coverage、marginal、no 三种状态间正确切换；
8. min_retention 低于门槛的物种不进入成功列表；
9. 例外物种需要显式开启，其他物种不受宽松阈值影响；
10. 默认 dry-run 不写文件；
11. valid bundle 被跳过；invalid bundle 被修复；
12. --rerun-all 只替换被强制选中的有效结果；
13. 一个物种失败不会中断整批；
14. excluded_by_design 不导致批次失败，其他 pending 导致失败；
15. GFF/CDS/PEP、GBFF、genome+GFF 三条输入路线至少有最小 roundtrip 测试；
16. source manifest 确定性、sidecar、篡改检测、hash-verified remap 和显式 repair；
17. 默认输出仅四件套，开启 reports 后才出现审计文件；
18. 第 5–6 步至少运行一次合成数据 smoke。

还需运行：
- Python 全量 pytest；
- Ruff；
- Mypy 或仓库现有静态检查；
- Shell bash -n；
- PowerShell 语法检查；
- Skill quick_validate；
- 原仓库已有的 DIAMOND/WGDI smoke 或发布门禁。

八、版本和交付

- 合并后版本必须单调递增，例如 3.9.0；不要继续使用 3.5.5 或伪称 3.8.0；
- pyproject.toml、version.py、CHANGELOG、README 中的版本必须一致；
- 说明该版是“3.8.0 主干 + 本地实验室规则”的合并版；
- 列出新增、保留、弃用和需要人工配置的项目；
- 最终报告实际修改的文件、测试命令、通过数量和仍未解决的问题；
- 若某个本地规则与目标仓库已有科学定义冲突，先明确记录冲突，再按本提示词中的本地默认实现；不要静默覆盖。

现在开始检查目标仓库，先输出一个简短的合并计划，然后实施、测试并报告。
```

---

## 五、给老师使用时需要注意的事项

1. 本文件描述的是“行为升级”，不是建议用本地文件做目录镜像覆盖。
2. 若老师 AI 使用的 Skill 仍是 3.5.5 或更早版本，应先把 3.8.0 的跨机器和布局能力补齐，再合入本文件中的本地规则。
3. 若老师 AI 使用的 Skill 已高于 3.8.0，应保留其新增能力，只移植尚未存在的本地行为。
4. 真实生物学结论仍需人工复核。四件套通过、`wgdi_ready=yes`、树拓扑或 Ks 峰都不能单独证明组装完整、物种关系或 WGD 事件。

---

## 六、本地证据索引

主要本地实现：

- `D:\lab-task\03_code\preprocess_complete_species.py`
- `D:\lab-task\03_code\pipeline\code\src\pgci_preprocess\selection.py`
- `D:\lab-task\03_code\pipeline\code\src\pgci_preprocess\pipeline.py`
- `D:\lab-task\03_code\pipeline\code\src\pgci_preprocess\source_manifest.py`
- `D:\lab-task\03_code\pipeline\code\src\pgci_preprocess\cli.py`
- `D:\lab-task\03_code\pipeline\skill-packages\plant-genome-wgdi-preprocess\SKILL.md`
- `D:\lab-task\03_code\pipeline\extra_stages\tree\第5-6步_使用说明.md`

主要验证：

- `pipeline/code`：201 passed。
- Skill 结构：valid。
- 本地包中的 `selection.py` 与主程序 `selection.py` 的 SHA-256 一致。
