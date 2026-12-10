# Plant Genome Preprocess Skill

面向植物比较基因组学的 Codex/WorkBuddy skill：把原始 GFF/GTF/GBFF、genome、
CDS 和蛋白 FASTA 整理为可追溯、可验证的 WGDI 四件套，再执行 DIAMOND/BLAST
同源比对、WGDI 点图/共线性块和可选 Ks 分析。

当前版本：**3.11.0** · 历史变更见 [CHANGELOG](CHANGELOG.md)

```text
发现输入 → 配对同一套组装 → 选择代表转录本 → 拼接翻译 CDS
→ 严格筛选序列 → 生成并验证四件套 → 人工确认染色体数 → 同源比对与 WGDI
```

核心原则是**证据链**：每个判断都留下输入指纹、拒绝原因、QC、染色体映射、
基因映射和运行状态。人工裁决绑定当前 QC 版本与 SHA-256，重跑后旧裁决自动
失效，必须重新确认。

## 适用与边界

适用：单物种注释标准化、数百到数千基因组的批量预处理与断点续跑、修复
`.gff3.txt`/角色混淆/多套组装/压缩输入、运行 DIAMOND/WGDI 前的四件套验收、
物种内与物种间共线性图和 Ks 块。

边界（硬护栏）：

- 序列相似性本身不构成系统发育或 WGD 结论，生物学判断由人做出。
- BUSCO/注释质量检查是证据，不是科学判断的替代品。
- 染色体级假设必须经人工裁决确认，技能不替你假定。

## 安装

要求 Python 3.11+。普通 GFF/FASTA 预处理只依赖标准库；GTF/GBFF 转换和完整
测试需要 Biopython。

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

## 下游工具

| 功能 | 工具 | 何时必需 |
| --- | --- | --- |
| 预处理四件套 | Python 3.11+ | 始终 |
| GBFF/GTF 转换 | Biopython | GBFF/GTF 输入 |
| CDS/PEP 备用提取 | gffread | 可选第二通道 |
| 同源比对 | DIAMOND 或 BLAST+ | 同源阶段 |
| 点图/共线性 | `wgdi==0.75` | WGDI 阶段 |
| Ks 分支 | MUSCLE、PAML `yn00`、Perl、PAL2NAL v14 | 启用 Ks 时 |
| Shell 入口 | Linux/WSL Bash 或 Windows Git Bash | 运行 Shell 入口时 |

先探测本机实际可见的工具（扫 `PATH`、conda 环境和 WSL 登录 shell）：

```bash
python3 -m pgci_preprocess toolchain --json
```

缺 gffread/BLAST/DIAMOND 不阻止预处理本身。

## 快速开始

```bash
# 1. 扫描数据，按内容识别文件角色（后缀只是提示），写 metadata/ 与项目根指针
python3 <skill>/pipeline/discover.py /path/to/raw-data --project-root /path/to/project

# 2. 建项目并登记物种（批量项目把目录放成 data/<show_id>_<Order>_<Family>(<Species>)/）
python3 -m pgci_preprocess init-project --project-root /path/to/project \
  --show-id 2848 --scientific-name "Morus notabilis" --order Rosales --family Moraceae \
  --genome genome.fasta.gz --gff annotation.gff3.gz --cds cds.fa.gz --pep pep.fa.gz

# 3. 先跑一个代表物种
python3 -m pgci_preprocess run --project-root /path/to/project --species <code>

# 4. 人工确认染色体数（证据写进裁决，绑定 QC 指纹）
python3 -m pgci_preprocess chromosomes --species <code>
python3 -m pgci_preprocess adjudicate --species <code> --confirmed-n <N> \
  --decision accept --reviewer "<reviewer>" --rationale "<karyotype-or-paper evidence>"

# 5. 验收
python3 -m pgci_preprocess validate --require-adjudication
python3 -m pgci_preprocess check-names
python3 -m pgci_preprocess audit
```

`run` 的筛选默认值：

| 参数 | 默认值 | 作用 |
| --- | ---: | --- |
| `--min-length-bp-per-sequence` | `10000000` | 长度严格大于该值时保留 |
| `--min-genes-per-sequence` | `500` | 代表基因数严格大于该值时保留 |
| `--coverage` | `0.90` | `wgdi_ready=yes` 的最低基因保留率 |
| `--max-sequences` | `200` | 每物种最多保留序列数（截断在 QC 中可观测） |
| `--sequence-mode` | `chromosomes` | `chromosomes` / `adaptive` / `from-map` |
| `--min-genes-per-chromosome` | `100` | 最终染色体基因数下限 |
| `--exclude-scaffolds` | 关闭 | 按注释染色体标记额外剔除 scaffold/contig |

两条长度/基因数规则是**严格 OR**：满足其一即保留。基因数下限设 `0` 只用于
明确审计过的碎片化组装，不作批量默认。`--exclude-scaffolds` 以注释证据为准
（region 带 `chromosome=` 或 `genome=chromosome`），整份组装无染色体标记时
不凭名字猜删。

WGD/Ks 分析建议加 `--require-complete-cds`，只接受同时有起始和终止密码子的
模型；拒绝原因记录为 `cds_missing_start_codon` / `cds_missing_stop_codon`。
默认允许可翻译的 5' 部分模型，共线性分析通常仍可用。

## 四件套输出

```text
wgdi_input/<Abbr>/
├── <Abbr>.pep          # 蛋白
├── <Abbr>.cds          # CDS
├── <Abbr>.new.gff      # 七列：sequence_id gene_id start end strand order source_gene_id
└── <Abbr>.lens         # 三列：sequence_id sequence_length_bp representative_gene_count
```

同目录保留审计材料：`gene_map.tsv`、`chr_map.tsv`、`chromosome_map.tsv`、
`removed_list.tsv`、`qc.json`、`qc_record.md`。

**四个核心文件必须成组使用**：过滤后的 GFF 不能与未过滤的 CDS/PEP 混搭。
`.new.gff` 是七列简化 GFF，不是九列 GFF3。

## 同源比对与 WGDI

```bash
cd <skill>/pipeline
bash run_homology.sh          # DIAMOND（或 HOMOLOGY_ENGINE=blast）
bash 2gen_wgdi_conf.sh all    # 生成扁平比较配置
bash 3run_wgdi.sh all         # 点图 + 共线性；阶段级指纹断点续跑
```

启用 Ks：`WGDI_KS=true bash 2gen_wgdi_conf.sh all && WGDI_KS=true bash 3run_wgdi.sh all`。
Windows 总控：`run_all_pipeline.ps1`（加 `-WithKs` 启用 Ks）。

结果在 `wgdi_output/results/`：点图 `<pair>.png`、共线性 `<pair>.icl`，Ks 分支
另有 `.ks`、`.bi.csv`、`.bi.tf.csv`、`.bi.c.csv`、`.bk.png`、`.kp.png`、`.pf.png`。

### 串联重复与短线块过滤

`WGDI_TANDEM` 默认 `false`：`[correspondence]`/`[blockks]`/`[kspeaks]` 按上游
WGDI 口径删除串联重复块（同染色体且坐标差 ≤ `tandem_length=200`）。
**`false` 是删除，`true` 是保留。**

`[peaksfit]` 读过滤后的 `<pair>.bi.tf.csv`，拟合曲线与 `kspeaks`/`blockks`
同口径；`WGDI_TANDEM=true` 时该表为原样拷贝，不删任何块。`WGDI_MIN_BLOCK`
（默认 0）再按块内基因对数下限剔除短线块，改动会触发相关阶段重算。

同一规则可离线单独跑：

```bash
python code/tools/filter_tandem.py Ako.bi.csv Ako.bi.tf.csv                # 只去串联重复
python code/tools/filter_tandem.py Ako.bi.csv Ako.bi.tf.csv --min-length 10  # 再删短线块
WGDI_MIN_BLOCK=10 bash 3run_wgdi.sh all                                    # 执行器内启用
```

点图轴标签用拉丁名缩写（`Oryza sativa → O. sativa`），文件名继续用物种缩写；
查不到拉丁名时退回缩写，不生成空标签。

## 证据与验收

来源清单（冻结物种索引用）：

```bash
python3 -m pgci_preprocess source-manifest build --project-root /path/to/project --output manifest.tsv
python3 -m pgci_preprocess source-manifest verify --manifest manifest.tsv
```

每个输入角色一行：路径、大小、SHA-256、内容级格式、转换链。修复只接受
证据支撑的 repair TSV，原始文件永不改动。

批量一条命令串起准备、预处理与验证：

```bash
python3 -m pgci_preprocess batch --project-root /path/to/project \
  --source-status resources/source_status.tsv --expected-count 20 \
  --extract-backend auto --sequence-mode chromosomes
```

先跑一个代表物种再放量；多进程不要同时写同一汇总/索引；正式验收用默认
SHA-256 校验，`--skip-hashes` 只用于调试。

最低发布门禁：四件套非空且扩展名正确；GFF 七列、坐标/排序/strand 合法；
GFF/CDS/PEP 基因 ID 集合一致；lens 与 GFF 一致；SHA-256 与 manifest 一致；
`wgdi_ready` 达标覆盖率；人工裁决与当前 QC 指纹一致。

## 分支功能速查

细节见 [快速上手](pipeline/QUICKSTART.md) 与 [实验室流程映射](pipeline/code/docs/WORKFLOW.md)。

- **提取后端**：`prepare --extract-backend auto|python|gffread`。内置 Python
  提取器始终可用；gffread 输出须过两道闸门（≥95% 记录映射回注释蛋白 ID、
  ≥95% CDS 长度为 3 的倍数且与蛋白翻译一致），任一失败即拒绝该后端。
- **错名数据**：`misnamed-data --root <data>` 扫描、`--fix` 只修“后追加后缀”
  一类；无法安全推断的只报告。内容决定类型，后缀只是提示。
- **格式转换**：`gffread-format --input a.gff3 --output a.gtf --target gtf`
  （或 `bed`）。
- **环境预检**：`doctor` / `preflight`；跨机器扫描与项目指针由 `discover` 维护。

## 项目结构

```text
<PROJECT_ROOT>/
├── data/<show_id>_<Order>_<Family>(<Species>)/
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
    ├── results/  ├── logs/  └── state/
```

## 故障排查

| 现象 | 优先检查 |
| --- | --- |
| `no_chromosome_sequences` | 确属碎片化组装后用 `--sequence-mode adaptive` |
| `wgdi_ready=marginal/no` | QC 保留率、被剔除序列与 `--coverage` |
| 大量基因因阅读框被拒 | CDS 与 GFF 是否同一组装；`toolchain` 与 gffread 闸门 |
| 文件存在却未被发现 | `misnamed-data`，按内容而非后缀确认 |
| gffread 找不到 | `toolchain --json`；`GFFREAD`、conda 环境或 WSL |
| import 到旧版本 | 从 `pipeline/code` 执行，或设 `PYTHONPATH="$PWD/src"` |
| Ks 图低 Ks 区仍密集 | 确认 `WGDI_TANDEM=false`；短线块用 `WGDI_MIN_BLOCK` |

## 验证

```bash
cd pipeline/code
python -m pytest -q
python -m ruff check src tests tools ../discover.py
python -m mypy src
python -m compileall -q src tools ../discover.py
```

发布冒烟回执在 `pipeline/validation/`（当前版本
`smoke-report-3.11.0.json`，真实 DIAMOND+WGDI+Ks 全链路）。

## 文档

- [Agent 执行规则](SKILL.md)
- [快速上手](pipeline/QUICKSTART.md)
- [实验室流程映射](pipeline/code/docs/WORKFLOW.md)
- [数据校验说明](pipeline/code/docs/data-validation.md)
- [发布验证](pipeline/VALIDATION.md)
- [变更记录](CHANGELOG.md)

## 授权

见 [LICENSE](LICENSE) 和 [THIRD_PARTY_NOTICES.md](pipeline/THIRD_PARTY_NOTICES.md)。