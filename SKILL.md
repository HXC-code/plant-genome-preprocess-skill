---
name: plant-wgdi-preprocess
description: 用 DIAMOND/BLAST 和 WGDI 分析植物基因组共线性，生成可追溯的四件套、点图、共线性块与可选 Ks 结果。适用于新项目扫描、单物种或批量预处理、染色体裁决、同源比对、WGDI 运行、断点续跑和结果审计。
---

# 植物基因组 WGDI 与 DIAMOND 分析

`pipeline/` 是完整可运行工程。每次任务沿同一条证据链推进：

**扫描 → 登记 → 预处理 → 验证 → 同源比对 → WGDI → 交付证据**

开始任务时先说明当前物种、输入位置、准备执行的步骤和最终产物，然后直接执行。

## 选择入口

- 新电脑、数据搬家或路径未知：从“步骤 0”开始。
- 已有项目且数据尚未登记：从“步骤 1”开始。
- 已有合格四件套：直接进入“步骤 3”或“步骤 4”。
- 已有 BLAST/DIAMOND 结果：进入“步骤 4”。
- 用户要求 Ks：执行“步骤 4”的可选 Ks 分支。

入口选择完成即给出项目根目录和本轮目标。

## 步骤 0：扫描项目

运行：

```bash
python3 <skill>/pipeline/discover.py <RAW_DATA_ROOT> \
  --project-root <PROJECT_ROOT>
```

数据已在 `<PROJECT_ROOT>/data/` 下时省略 `<RAW_DATA_ROOT>`。脚本按内容识别
genome、CDS、蛋白和注释文件，配对同一套组装，并写入：

```text
metadata/machine_paths.json
metadata/download_inventory.tsv
metadata/sequence_mode.tsv
metadata/discovery_report.tsv
```

需要检查解释器或外部工具时运行：

```bash
python3 -m pgci_preprocess doctor
bash <skill>/pipeline/bin/wgdi --version
```

完成标准：项目指针对应本轮项目，清单中的物种数量与扫描发现一致，每个物种都有
明确的输入角色或具体失败原因。

遇到文件角色冲突、格式异常或新机器环境问题，读取
[`pipeline/QUICKSTART.md`](pipeline/QUICKSTART.md) 和
[`pipeline/code/docs/data-validation.md`](pipeline/code/docs/data-validation.md)。

## 步骤 1：登记输入

安装预处理程序：

```bash
cd <skill>/pipeline/code
python3 -m pip install -e ".[gbff]"
```

建立项目并登记物种：

```bash
python3 -m pgci_preprocess init-project --project-root <PROJECT_ROOT>

python3 -m pgci_preprocess init-project \
  --project-root <PROJECT_ROOT> \
  --show-id <SHOW_ID> \
  --scientific-name "<SPECIES>" \
  --order "<ORDER>" \
  --family "<FAMILY>" \
  --genome <GENOME> \
  --gff <GFF> \
  --cds <CDS> \
  --pep <PEP>
```

批量项目将物种目录放在：

```text
<PROJECT_ROOT>/data/<show_id>_<Order>_<Family>(<Species>)/
```

然后检查 `metadata/download_inventory.tsv`，按需运行 `prepare` 和 `batch`。

完成标准：目标物种完成登记，`doctor` 的失败项均给出具体文件或工具，批量清单中的
每个输入角色都能解析到唯一来源。

## 步骤 2：预处理与人工裁决

按扫描结果运行：

```bash
python3 -m pgci_preprocess run --sequence-mode from-map
```

显式模式：

```bash
python3 -m pgci_preprocess run --sequence-mode chromosomes
python3 -m pgci_preprocess run --sequence-mode adaptive
```

`adaptive` 用于用户确认过的碎片化组装。替换有效结果时增加 `--overwrite`；保留
筛选前快照时增加 `--keep-all`。

序列进入 WGDI 的硬条件是**长度 > 10 Mb（严格大于）或代表基因数 > 500
（严格大于）**，器官序列始终排除。`--sequence-mode` 可以进一步限制为染色体，
但任何模式都不能重新带回两项都不达标的序列。`--coverage` 决定
`wgdi_ready=yes` 的最低基因保留率；`eligible_sequences`、`kept_sequences` 和
`truncated` 记录在 QC 中。WGD/Ks 项目通常增加 `--require-complete-cds`。

查看并确认候选序列：

```bash
python3 -m pgci_preprocess chromosomes --species <CODE>

python3 -m pgci_preprocess adjudicate \
  --species <CODE> \
  --confirmed-n <N> \
  --decision accept \
  --reviewer "<REVIEWER>" \
  --rationale "<EVIDENCE>"
```

执行质量门禁：

```bash
python3 -m pgci_preprocess validate --require-adjudication
python3 -m pgci_preprocess check-names
python3 -m pgci_preprocess audit
```

每个物种输出：

```text
wgdi_input/<Abbr>/<Abbr>.pep
wgdi_input/<Abbr>/<Abbr>.cds
wgdi_input/<Abbr>/<Abbr>.new.gff
wgdi_input/<Abbr>/<Abbr>.lens
```

同目录保留 `chromosome_map.tsv`、`gene_map.tsv`、`chr_map.tsv`、
`removed_list.tsv`、`qc.json` 和 `qc_record.md`。

完成标准：四件套齐全，GFF/CDS/PEP 的基因 ID 一致，坐标与 lens 通过校验；
`wgdi_ready`、人工裁决和 QC 状态均可逐物种复核。

表示例选择、序列过滤和交付格式发生变化时，先读取
[`pipeline/code/docs/WORKFLOW.md`](pipeline/code/docs/WORKFLOW.md) 和
[`pipeline/VALIDATION.md`](pipeline/VALIDATION.md)。

## 可选工具与输入诊断

预处理不要求外部二进制。先运行：

```bash
python3 -m pgci_preprocess toolchain --json
```

`gffread` 只作为 genome+GFF 的第二后端。`prepare` / `batch` 使用
`--extract-backend auto|python|gffread`；`auto` 先运行内置提取器，失败后才尝试
gffread。gffread 输出必须同时通过 95% 蛋白 ID 映射和 95% ORF 自洽闸门，否则
不能写入四件套。

发现可疑扩展名：

```bash
python3 -m pgci_preprocess misnamed-data --root <DATA_ROOT>
python3 -m pgci_preprocess misnamed-data --root <DATA_ROOT> --fix
```

内容决定文件类型，后缀只是提示。`--fix` 只改名明确追加了 `.txt` 的文件。

注释格式转换：

```bash
python3 -m pgci_preprocess gffread-format \
  --input annotation.gff3 --output annotation.gtf --target gtf
```

点图轴标签使用 `O. sativa` 这种“属名缩写 + 种加词”形式；BLAST、ICL、Ks 文件名
仍使用物种缩写。

## 步骤 3：DIAMOND/BLAST 同源比对

运行：

```bash
cd <skill>/pipeline
bash run_homology.sh
```

兼容入口：

```bash
bash 1run_diamond.sh
bash 1run_blast.sh
```

默认参数为 DIAMOND `very-sensitive`、e-value `1e-5`，执行物种内和物种间有序
两两比较。结果写入：

```text
wgdi_input/blast/<LEFT>_pep/<LEFT>_<RIGHT>.blast
```

运行状态记录在 `metadata/species_map.tsv` 和
`metadata/skipped_species.txt`。

完成标准：计划中的每个比较对都有非空结果；被跳过物种均记录 readiness、QC 或
人工裁决原因。

## 步骤 4：WGDI 共线性与可选 Ks

生成配置并运行：

```bash
bash 2gen_wgdi_conf.sh all
bash 3run_wgdi.sh
```

只做跨物种比较：

```bash
bash 2gen_wgdi_conf.sh different
bash 3run_wgdi.sh different
```

核心产物：

```text
wgdi_output/results/<pair>.png
wgdi_output/results/<pair>.icl
```

运行器按输入、配置和启动器指纹断点续跑。需要 Ks 时：

```bash
WGDI_KS=true bash 2gen_wgdi_conf.sh all
WGDI_KS=true bash 3run_wgdi.sh
```

Ks 分支追加：

```text
.ks  .bi.csv  .bi.c.csv  .bk.png  .kp.png  .pf.png
```

Windows 使用：

```powershell
powershell -ExecutionPolicy Bypass -File <skill>\pipeline\run_all_pipeline.ps1
powershell -ExecutionPolicy Bypass -File <skill>\pipeline\run_all_pipeline.ps1 -WithKs
```

只读检查使用 `-CheckOnly` 或 `-DryRun`。

完成标准：每个计划比较都有有效的 `.png` 和 `.icl`；Ks 分支的六类追加产物均通过
内容完整性检查。断点续跑后，最终产物与本轮输入和配置指纹一致。

## 结果交付

交付摘要包含：

- 项目根、物种代码和输入来源；
- 实际执行的步骤与关键参数；
- readiness、人工裁决和 QC 状态；
- 完成的比较数量及结果目录；
- 跳过或失败的物种、原因和下一步操作；
- 四件套、点图、共线性块和可选 Ks 的准确路径。

完成标准：用户可从摘要定位每个结论对应的输入、命令、QC 和结果文件。

## 工作规则

1. 代表转录本按“蛋白长度最长优先，其次 CDS 最长，最后按稳定转录本 ID
   字典序”选择。
2. 每项筛选写入 `removed_list.tsv`、`chr_map.tsv` 或 QC，并保留原因。
3. 严格染色体模式遇到 `no_chromosome_sequences` 时先显示候选序列和证据；
   用户确认碎片化后改用 `--sequence-mode adaptive`。
4. 人工裁决绑定 QC 版本和 SHA-256；预处理重跑后重新确认。
5. Ks 在用户要求时通过 `WGDI_KS=true` 或 Windows `-WithKs` 启用。
6. 输入指纹（路径、字节数、SHA-256）保存在每个物种的 `qc.json`。
7. 调整项目体积时使用 `run --keep-all`、`prune --all-snapshots` 和
   `prune --compat-links`，让索引同步更新。
8. CDS 拼接必须应用 GFF phase；未知 strand 只计数跳过，不中止整份注释。
9. 只有在明确审计碎片化组装时才把基因数阈值设为 0；默认保持 500。
10. 需要纯染色体级点图时使用 `--exclude-scaffolds`。注释中的染色体标记优先于
    序列名称；整份组装没有任何染色体标记时不得据此删空。

## 参考资料

- 新机器、安装和故障排查：
  [`pipeline/QUICKSTART.md`](pipeline/QUICKSTART.md)
- 实验室步骤映射：
  [`pipeline/code/docs/WORKFLOW.md`](pipeline/code/docs/WORKFLOW.md)
- 输入格式与异常处理：
  [`pipeline/code/docs/data-validation.md`](pipeline/code/docs/data-validation.md)
- 发布门禁与验证回执：
  [`pipeline/VALIDATION.md`](pipeline/VALIDATION.md)
- WGDI 启动器：
  [`pipeline/bin/wgdi`](pipeline/bin/wgdi)
