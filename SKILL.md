---
name: plant-genome-wgd-pipeline
description: >-
  WGDI 四件套预处理与 DIAMOND/Ks 共线性分析流水线（整体流程第 2/3/4 步）。当用户需要：
  (1) 探查目录并将原始 GFF/GTF/GBFF/FASTA 规范化为 WGDI 四件套；
  (2) 对全部物种执行种内自比对点图、共线性（同时产出原始 .icl.raw 与串联清洗后 .icl.tf）、Ks 与峰值拟合；
  (3) 对人工选定的物种对（A:B）执行种间比对与 Ks 分析时调用。
---

# 植物基因组 WGD 分析流水线（第 2–4 步）

统一 CLI：`python -m pgci_preprocess`（WGDI 入口 `pipeline/bin/wgdi_entry.py`，基于 `wgdi==0.75` + `wgdi_compat`）。生产链零 shell 依赖、零写死路径，同时支持独立输出目录（`--output-dir`）与实验根树（`--lab-root`）。

## 第一步：交互确认目标与数据路径

使用宿主 IDE 的交互提问/弹窗工具（`AskUserQuestion` / `ask_question`，不可用时给编号选项）向用户收集以下三项，再读取或执行任何后续步骤：

1. **执行分支**：第 2 步预处理 / 第 3–4 步种内自比对 / 第 3–4 步种间比对（A vs B）/ 全链 2→3→4 / 仅环境体检。
2. **输入路径**：原始数据或四件套所在的目录或文件路径。
3. **输出目录**：结果保存位置（用户未指定时建议 `<输入父目录>/wgd_results`）。

**完成判据**：用户已明确回复目标分支、输入路径与输出路径。

## 第二步：只读环境预检与数据探查

```bash
python -m pgci_preprocess doctor --workflow full --env-only --json
python -m pgci_preprocess inspect --path "<输入路径>" --json
```

若 `doctor` 报缺失工具（`diamond`/`muscle`/`yn00`/`perl`/`pal2nal`）、`MUSCLE v3` 或 `pandas >= 3`，暂停并给出 [README.md](README.md) 中的对应安装命令后再继续；若 `inspect` 报候选文件歧义或 `.txt`/`.md` 伪装后缀，向用户列出文件请其指定。

**完成判据**：所选分支所需的 `doctor` 检查全部就绪，且输入目录中每个物种的文件角色或四件套状态均已明确。

## 第三步：预览清单并人工确认参数

向用户展示探查结果与 `--dry-run` 预览，并通过交互弹窗确认具体执行口径：

- **预处理分支（第 2 步）**：确认物种拉丁名（`--species`）、可选缩写（`--code`），以及筛选口径（默认保留长度 `> 10 Mb` 或代表基因数 `> 500` 的非细胞器序列；可选 `--exclude-scaffolds`、`--require-complete-cds`）。
- **种内自比对分支（第 3–4 步）**：**默认面向扫描到的全部合格物种运行**；执行 `wgdi-run --dry-run` 展示全部待跑物种清单，请用户确认全量运行或指定 `--codes`/`--limit`，并确认 `--stage`（`dotplot` / `icl` / `all`）、三层串联清洗（默认全开）及并发资源（`--workers` / `--threads` / `--shards` / `--timeout`）。
- **种间比对分支（第 3–4 步 A vs B）**：**仅在用户显式指定具体物种对后运行**；先向用户列出可用物种缩写与拉丁名，请用户勾选或输入具体 `A:B` 物种对（或提供两列 `pairs.tsv`），再运行 `wgdi-run ... --pair A:B --dry-run` 回显配对清单并确认。

**完成判据**：用户已对 `--dry-run` 展示的全部物种或选定物种对以及运行参数明确回复确认。

## 第四步：执行选定分支

### 分支 A：第 2 步预处理（原始数据 → 四件套）

```bash
python -m pgci_preprocess preprocess-species \
  --species "Arabidopsis thaliana" \
  --input-dir "<原始物种目录>" \
  --output-dir "<四件套输出目录>"
```

支持 GFF/GFF3、GTF、GBFF 或 genome+GFF 自动派生，可用 `--gff`/`--cds`/`--pep`/`--genome`/`--gbff`/`--code` 显式覆盖。多物种项目或总表驱动见 [references/prepare.md](references/prepare.md)。

### 分支 B：第 3–4 步种内自比对（默认全量物种）

```bash
python -m pgci_preprocess scan --data-root "<四件套目录>" --out selection.tsv
python -m pgci_preprocess wgdi-run \
  --manifest selection.tsv \
  --output-dir "<WGD输出目录>" \
  --stage all --workers 4 --threads 4 --shards 4
```

- **串联重复三层清洗（默认全开）**：源头层 `*.blast.tf` 喂给 `-d`/`-icl`/`-bi`；区块层在 `-ks` 前产出 `*.icl.tf` 喂给 `-ks`/`-bi`，并在 `*.bi.tf.csv` 复核后喂给 `-c`/`-bk`/`-kp`/`-pf`；同时始终保留并发布未清洗的原始共线性 `*.icl.raw`。规则详见 [references/tandem-cleaning.md](references/tandem-cleaning.md)。
- **分阶段与断点续跑**：`--stage` 可选 `dotplot`、`icl`、`icl-raw`、`ks`、`all`（`icl-raw` 与 `ks` 串行运行）；指纹一致跳过，重跑加 `--force`；大物种加 `--timeout 86400`。

### 分支 C：第 3–4 步种间比对（仅人工选定 A vs B）

```bash
python -m pgci_preprocess wgdi-run \
  --data-root "<四件套目录>" \
  --output-dir "<WGD输出目录>" \
  --pair Ath:Osa \
  --stage all --workers 2 --threads 4 --shards 4
```

支持重复 `--pair A:B` 或 `--pairs-file pairs.tsv`。种间模式自动设置 `tandem = true`（不做串联清洗），自动拼接去重检验后的 `{A}_vs_{B}.{cds,pep}`。

**完成判据**：所执行的命令退出码为 `0`（Windows 下若 `-ks` 异常慢，检查 `ks.log` 是否出现 `DOSKEY` 与 `System32` PATH 问题）。

## 第五步：产物验收

- **第 2 步验收**：每个目标物种目录下存在非空 `{Code}.{pep,cds,new.gff,lens,qc.json}` 且 `status=OK`；输入格式与验收规则见 [references/wgdi-input-contract.md](references/wgdi-input-contract.md) 与 [references/validation-rules.md](references/validation-rules.md)。
- **种内自比对验收**：运行 `python -m pgci_preprocess check-wgdi-outputs --folder "<物种结果目录>" --prefix "<Code>"` 返回退出码 `0`，且 11 个文件齐全（`png`、`ks`、`bi.csv`、`bi.tf.csv`、`bi.c.csv`、`bk.png`、`kp.png`、`pf.png`、`ks_summary.tsv`、`icl.raw`、`icl.tf`）。
- **种间比对验收**：运行 `python -m pgci_preprocess check-wgdi-outputs --folder "<输出目录>/pairs/<A>_vs_<B>" --prefix "<A>_vs_<B>" --inter-species` 返回退出码 `0`，且 9 个文件齐全（`png`、`icl`、`ks`、`bi.csv`、`bi.c.csv`、`bk.png`、`kp.png`、`pf.png`、`ks_summary.tsv`）。

**完成判据**：所有目标物种/物种对全部通过对应验收检查，无缺失或损坏产物。

## 参考文档（按需读取）

| 何时读取 | 文档 |
| --- | --- |
| 使用 `init-project`/`run`/`prepare-batch` 管理多物种项目 | [references/prepare.md](references/prepare.md) |
| 了解目录层级、`selection.tsv` 表头与 scaffold 排除口径 | [references/scan-and-select.md](references/scan-and-select.md) |
| 调整串联清洗阈值或排查残留串联块 | [references/tandem-cleaning.md](references/tandem-cleaning.md) |
| 核对七列 `.new.gff`、`.lens` 与序列格式细节 | [references/wgdi-input-contract.md](references/wgdi-input-contract.md) |
| 执行项目级 `validate` 与 `wgdi_ready` 门禁 | [references/validation-rules.md](references/validation-rules.md) |

边界：系统发育树、多重共线性圈图与 WGD 生物学定年（整体流程第 5–8 步）不在本技能范围。改动源码后运行 `python pipeline/code/tools/sync_skill_package.py` 同步镜像。
