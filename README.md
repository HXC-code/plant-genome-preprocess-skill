# 植物基因组 WGD 分析流水线技能（`plant-genome-wgdi-pipeline` v4.2.1）

一个面向植物比较基因组学与全基因组加倍（WGD）分析的 **AI Agent Skill + 可复现 Python CLI（`pgci-preprocess`）**：

1. **数据预处理与质控（四件套生成）**：将原始 `GFF/GFF3`、`GTF`、`GBFF/GenBank` 或 `基因组 FASTA + GFF` 规范化为可审计、经校验的 WGDI 四件套（`{Code}.pep`、`{Code}.cds`、`{Code}.new.gff`、`{Code}.lens`）。
2. **DIAMOND 同源序列比对**：运行 `very-sensitive`（`E-value 1e-5`）序列比对，同时支持**全部物种的种内自比对**与**人工选定物种对（A vs B）的种间比对**。
3. **WGDI 共线性、Ks 与峰值拟合**：自动执行点图（`-d`）、共线性（`-icl`）、分片 `NG86`/`YN00` Ks 计算（`-ks`）、区块信息（`-bi`）、同源对应（`-c`）、区块 Ks 图（`-bk`）、Ks 峰图（`-kp`）及高斯峰值拟合（`-pf`）。

---

### 1. 面向 AI 调用的交互确认引导
当 Claude Code、Cursor、Codex、Antigravity、WorkBuddy 等 AI 助手调用本技能时，由于未知用户数据的存放位置与分析意图，技能会引导 AI 按三步交互执行：
- **先弹窗提问确认**：确认本次要跑的步骤（预处理 / 种内自比对 / 种间比对 / 全流程）、输入目录和输出目录。
- **只读预检与探查**：自动运行 `doctor --workflow full --env-only` 检查运行环境，并用 `inspect` 识别目录里是原始下载文件还是现成四件套。
- **预览确认后再运行**：
  - **种内自比对**：默认对扫描到的**全部**合格物种运行，展示 `--dry-run` 清单供确认。
  - **种间比对（A vs B）**：强制由**人工显式挑选**具体对比物种对（`--pair A:B` 或 `pairs.tsv`），不自动盲目跑全组合。

### 2. 串联重复三层清洗与双 `.icl` 产物机制
保留原始未清洗的 `.icl`，并使用清洗后的 `.icl` 完成点图与 Ks，种内自比对阶段默认开启三层串联重复清洗：

| 层级 | 输入/作用对象 | 生成/输出文件 | 实际用途 |
| --- | --- | --- | --- |
| **原始保留** | 未清洗 `{Code}.blast` | **`{Code}.icl.raw`** | 保留所有串联重复的原始共线性文件，用于对照清洗前后差异 |
| **源头基因对层** | `{Code}.blast` + `{Code}.new.gff` | `{Code}.blast.tf` | 剔除同染色体相邻串联同源对，**直接喂给点图（`-d`）、共线性（`-icl`）与 `-bi`** |
| **区块层（提前落点）** | 工作目录 `{Code}.icl` | **`{Code}.icl.tf`** | 按同染色体基因序差 `≤ 200` 整块剔除串联重复区块，**喂给 `-ks` 与 `-bi`**（使 `.ks` 从源头不含串联对） |
| **区块层（复核）+ WGDI 内建** | `{Code}.bi.csv` | `{Code}.bi.tf.csv` | 幂等复核并同步传递 `--remove-tandem`，**喂给 `-c`、`-bk`、`-kp` 与 `-pf`（peaksfit）** |

> 无论运行 `--stage icl`、`--stage ks` 还是 `--stage all`，程序都会**同时生成并发布 `{Code}.icl.raw`（未清洗）与 `{Code}.icl.tf`（已清洗）**。种间比对（`A vs B`）则自动关闭串联重复过滤（`tandem = true`），产出 `{A}_vs_{B}.icl`。

---

## 环境安装与自检（仅需一次）

要求 **Python ≥ 3.11（推荐 3.12）**；`pandas` 必须锁定为 **2.x**（`pandas 3.x` 会破坏 `wgdi==0.75`）；**MUSCLE 必须 ≥ 5.0**（旧版 MUSCLE 3.8 参数为 `-in/-out`，与本流水线使用的 `-align/-output` 不兼容，`-ks` 阶段会失败，`doctor` 会自动拦截报错）。

推荐先用 `conda` / `mamba` 一行创建包含全部生物信息学二进制工具的环境：

```bash
conda create -n wgd -c conda-forge -c bioconda python=3.12 diamond "muscle>=5" paml perl -y
conda activate wgd
```

随后拉取本仓库（推荐直接克隆到 AI 技能目录，使目录名与 `SKILL.md` 中的 `plant-genome-wgdi-pipeline` 保持一致）、安装 Python 依赖与 PAL2NAL，并运行只读环境体检：

```bash
git clone https://github.com/HXC-code/plant-genome-preprocess-skill.git ~/.cursor/skills/plant-genome-wgdi-pipeline
cd ~/.cursor/skills/plant-genome-wgdi-pipeline

# 1. 安装预处理与流水线 CLI（如需处理 GBFF/GenBank 请保留 [gbff]）
pip install -e ".[gbff]"

# 2. 安装经过兼容性验证的 WGDI 运行时（wgdi==0.75 + pandas 2.x）
pip install -r requirements-wgdi-validated.txt

# 3. 从官方源安装 PAL2NAL v14（自动做 SHA-256 校验，-ks 阶段必需）
python tools/install_pal2nal.py

# 4. 运行只读环境体检
python -m pgci_preprocess doctor --workflow full --env-only
```

若不使用 Conda 统一管理，也可自行将 `diamond`、`muscle`（`>=5`）、PAML `yn00`、`perl` 加入系统 `PATH`，或分别通过环境变量 `DIAMOND`、`WGDI_MUSCLE`、`WGDI_YN00`、`WGDI_PERL_BIN` 指定可执行文件路径。

---

## 快速上手

> 下方命令统一采用通用 `bash`（`\` 换行）写法；Windows PowerShell 用户可将整行命令合并为单行执行，或在 AI 助手中直接调用由 AI 自动执行。

### 1. 只读探查任意数据目录
```bash
python -m pgci_preprocess inspect --path "<你的数据目录>"
```

### 2. 单物种预处理（支持 GFF/GTF/GBFF/genome+GFF 自动派生）
```bash
python -m pgci_preprocess preprocess-species \
  --species "Arabidopsis thaliana" \
  --input-dir "<原始物种目录>" \
  --output-dir "<四件套输出目录>"
```
> 若输入目录下包含多个原始物种子目录，调用本 Skill 时 AI 会先用 `inspect` 逐个识别并在确认物种名后依次批量执行 `preprocess-species`；如需多物种项目制管理或总表批处理，也可查阅 [references/prepare.md](references/prepare.md)。

### 3. 种内自比对（默认全量物种）
```bash
# 预览将要处理的全部物种
python -m pgci_preprocess wgdi-run --data-root "<四件套目录>" --output-dir "<WGD输出目录>" --dry-run

# 全链运行：DIAMOND 自比对 → 点图 → 双份 icl → 分片 Ks → peaksfit
python -m pgci_preprocess wgdi-run \
  --data-root "<四件套目录>" \
  --output-dir "<WGD输出目录>" \
  --stage all --workers 4 --threads 4 --shards 4
```

### 4. 种间比对（仅限人工选定物种对 A:B）
```bash
# 预览人工挑选的物种对（也可用 --pairs-file pairs.tsv 传入两列清单）
python -m pgci_preprocess wgdi-run --data-root "<四件套目录>" --pair Ath:Osa --pair Ath:Vvi --dry-run

# 执行种间比对与 Ks 分析
python -m pgci_preprocess wgdi-run \
  --data-root "<四件套目录>" \
  --output-dir "<WGD输出目录>" \
  --pair Ath:Osa \
  --stage all --workers 2 --threads 4 --shards 4
```

---

## 输出产物清单

- **种内自比对（`<输出目录>/<Code>/` 下共 11 个文件）**：
  - 点图与共线性：`{Code}.png`、`{Code}.icl.raw`（未清洗）、`{Code}.icl.tf`（串联清洗后）
  - Ks 与拟合图：`{Code}.ks`、`{Code}.bi.csv`、`{Code}.bi.tf.csv`、`{Code}.bi.c.csv`、`{Code}.bk.png`、`{Code}.kp.png`、`{Code}.pf.png`、`{Code}.ks_summary.tsv`
  - 验收命令：`python -m pgci_preprocess check-wgdi-outputs --folder "<结果目录>" --prefix "<Code>"`
- **种间比对（`<输出目录>/pairs/<A>_vs_<B>/` 下共 9 个文件）**：
  - `{P}.png`、`{P}.icl`、`{P}.ks`、`{P}.bi.csv`、`{P}.bi.c.csv`、`{P}.bk.png`、`{P}.kp.png`、`{P}.pf.png`、`{P}.ks_summary.tsv`
  - 验收命令：`python -m pgci_preprocess check-wgdi-outputs --folder "<结果目录>" --prefix "<P>" --inter-species`

---

## 仓库目录结构

```text
plant-genome-wgdi-pipeline/
├── SKILL.md                          # Agent Skill 主入口（交互确认 → 预检 → 执行 → 验收）
├── README.md                         # 本说明文档
├── CHANGELOG.md                      # 版本变更记录
├── pyproject.toml                    # 包配置与依赖声明
├── requirements-wgdi-validated.txt   # 已验证的 WGDI 运行时依赖（wgdi==0.75 + pandas 2.x）
├── agents/openai.yaml                # Codex/Agent Skill 元数据
├── bin/wgdi_entry.py                 # WGDI 统一启动入口（wgdi==0.75 + compat 补丁）
├── src/pgci_preprocess/              # 核心源码（预处理 / inspect / scan / wgdi_run / tandem / compat）
├── scripts/                          # 兼容入口薄壳
├── tools/                            # PAL2NAL 安装与冒烟验证工具
├── resources/                        # 物种缩写表、格式例外表与参考排除清单
├── references/                       # 预处理、scan、串联清洗、输入契约与验收参考文档
├── docs/                             # 架构决策与校验规范文档
└── tests/                            # 自动化测试套件
```

## 安装为 AI Agent Skill

将本仓库克隆或软链接到对应 Agent 的技能目录即可使用（保持目录名为 `plant-genome-wgdi-pipeline`）：
- Cursor：`~/.cursor/skills/plant-genome-wgdi-pipeline/`
- Codex：`~/.codex/skills/plant-genome-wgdi-pipeline/`
- 通用 Agent：`~/.agents/skills/plant-genome-wgdi-pipeline/`

## 适用边界

本工具聚焦于**数据预处理、DIAMOND 同源比对与 WGDI 统计绘图**；系统发育树构建、多重共线性比对列表、圈图绘制与 WGD 生物学定年结论需由研究者结合文献与下游工具完成。

---

## 许可与致谢

- 本仓库源代码采用 [MIT License](LICENSE)。
- 外部依赖工具（`DIAMOND`、`WGDI`、`MUSCLE`、`PAML/yn00`、`Perl`、`PAL2NAL`）均由用户独立安装并适用各自开源许可，详见 [THIRD_PARTY_NOTICES.md](THIRD_PARTY_NOTICES.md)。
