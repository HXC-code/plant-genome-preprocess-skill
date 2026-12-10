---
name: plant-genome-wgdi-pipeline
description: 规范植物基因组注释、生成并验证 WGDI 四件套，执行物种内或物种间 DIAMOND、点图、共线性和可选 Ks。适用于批量预处理、输入诊断、结果审计和从旧目录布局迁移。
---

# Plant Genome Preprocess

目标是用一条可追溯的数据链完成：

```text
原始数据 → 四件套 → QC → DIAMOND → WGDI → 交付证据
```

代码根就是当前仓库根目录。不要寻找 `pipeline/code` 或
`skill-packages` 旧层级。

## 先确认范围

开始前说明：

- 实验根目录；
- 本轮物种或目；
- 输入位置；
- 将执行的阶段；
- 最终交付目录。

实验根通过 `01_data` 和 `02_processed_data` 识别，不按目录层级硬编码。

## 预处理

默认只审计：

```bash
python scripts/preprocess_complete_species.py
```

生成或修复四件套：

```bash
python scripts/preprocess_complete_species.py --process
```

只处理指定物种：

```bash
python scripts/preprocess_complete_species.py \
  --species <show_id,...> \
  --process
```

需要完整 CDS：

```bash
python scripts/preprocess_complete_species.py \
  --process \
  --require-complete-cds
```

需要只保留染色体级序列：

```bash
python scripts/preprocess_complete_species.py \
  --process \
  --exclude-scaffolds
```

完成标准：目标物种在
`02_processed_data/<中文目>_<拉丁目>/<缩写>/` 下具有非空
`.pep`、`.cds`、`.new.gff`、`.lens`，且 QC 可读、拒绝原因已检查。

## 输入诊断

运行：

```bash
python scripts/preprocess_complete_species.py --check-names
python scripts/preprocess_complete_species.py --tool-check
python -m pgci_preprocess toolchain --json
```

文件类型由内容判断；后缀只作为提示。发现数据藏在 `.txt` 名称下时使用：

```bash
python -m pgci_preprocess misnamed-data --root <data-root>
```

完成标准：每个目标物种都有唯一、明确的 GFF/CDS/PEP/genome 角色；工具缺失
给出具体名字，而不是笼统失败。

## 物种内自比对

先 dry-run：

```bash
python scripts/run_wgd_parallel.py --dry-run
```

执行：

```bash
python scripts/run_wgd_parallel.py \
  --stage all \
  --workers 4 \
  --threads 3
```

可用阶段：`dotplot`、`ks`、`all`。

完成标准：计划中的物种在
`04_wgdi/<中文目>_<拉丁目>/<缩写>/` 下具有有效 `<缩写>.png`；Ks 阶段另外
具有 `.ks`、`.bi.csv`、`.bi.tf.csv`、`.kp.png`、`.pf.png` 和非空摘要。

## 旧同源与 WGDI 总控

```bash
bash compat/run_homology.sh
```

Windows 总控：

```powershell
powershell -ExecutionPolicy Bypass `
  -File compat/run_all_pipeline.ps1
```

完成标准：每个计划比较都有非空 BLAST/DIAMOND 结果；WGDI 点图和共线性产物通过
内容检查；跳过物种均记录原因。

## 规则

1. 每个基因保留一个代表转录本：蛋白最长 → CDS 最长 → 稳定 ID。
2. 非细胞器序列仅当长度 > 10 Mb 或代表基因数 > 500 时进入四件套。
3. 细胞器始终排除。
4. GFF phase 必须参与拼接；未知 strand 的 CDS 行计数跳过。
5. GFF、CDS、PEP 的基因 ID 集合必须一致。
6. 四件套必须成组使用，不能混搭不同过滤版本。
7. 原始数据不可改写；派生结果写入数据区，不写回代码区。
8. 旧编号脚本只存在于 `compat/`，不得新增同类入口。

## 代码修改

唯一实现源是 `src/pgci_preprocess`：

```text
src/      库实现
scripts/  稳定执行入口
tests/    自动化测试
tools/    确定性辅助工具
docs/     架构、迁移和契约
compat/   旧命令兼容层
```

修改后执行：

```bash
python -m pytest -q
python -m ruff check src tests scripts tools
python -m mypy src --ignore-missing-imports
```

## 参考资料

- 完整工作流：[references/workflow.md](references/workflow.md)
- 四件套格式：[references/wgdi-input-contract.md](references/wgdi-input-contract.md)
- 验证规则：[references/validation-rules.md](references/validation-rules.md)
