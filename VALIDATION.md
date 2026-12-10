# Validation

本技能的最低验收条件：

```powershell
python -m pytest -q
python -m ruff check src tests scripts tools
python -m mypy src --ignore-missing-imports
python -m compileall -q src tools scripts
```

结构验收：

- 根目录存在 `src/`、`scripts/`、`tests/`、`docs/`、`tools/`、
  `resources/`、`bin/` 和 `compat/`。
- 不存在 `preprocess/`、`pipeline/`、`extra_stages/`、`skill-packages/`。
- `scripts/preprocess_complete_species.py` 能定位实验根和包源。
- `scripts/run_wgd_parallel.py --dry-run` 能在实验根内扫描目标物种。
- 旧兼容脚本语法通过 `bash -n`。

行为验收：

- 目标物种四件套存在且非空。
- GFF、CDS、PEP ID 集合一致。
- lens 与 GFF 的序列和基因数一致。
- 细胞器与不合格序列被排除并留下可复核记录。
- 点图、共线和 Ks 产物通过内容完整性检查。

本技能不声明：

- 新版本发布；
- Git tag/Release；
- 全量 109 物种重跑；
- 新的生物学 WGD 结论。
