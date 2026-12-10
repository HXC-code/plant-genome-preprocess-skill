# Layout Migration

## Mapping

| 旧位置 | 新位置 |
| --- | --- |
| `preprocess/preprocess_complete_species.py` | `scripts/preprocess_complete_species.py` |
| `pipeline/code/src/` | `src/` |
| `pipeline/code/tests/` | `tests/` |
| `pipeline/code/tools/` | `tools/` |
| `pipeline/code/docs/` | `docs/` |
| `pipeline/code/resources/` | `resources/` |
| `pipeline/scripts/run_wgd_parallel.py` | `scripts/run_wgd_parallel.py` |
| `pipeline/extra_stages/blast/` | `scripts/optional/blast/` |
| `pipeline/extra_stages/wgdi/` | `scripts/optional/wgdi/` |
| `pipeline/skill-packages/.../SKILL.md` | `SKILL.md` |
| `pipeline/skill-packages/.../references/` | `references/` |
| `pipeline/0check_data.sh` … `6run_wgdi.sh` | `compat/` |
| `pipeline/.github/` | `.github/` |
| `pipeline/bin/` | `bin/` |
| `pipeline/resources/` 中小表 | `resources/` |

## Removed duplication

- `pipeline/code`：仓库根已经承担包根。
- `extra_stages`：并入 `scripts/optional`。
- `skill-packages`：技能入口直接放根目录。
- 根级编号脚本：并入 `compat`。
- `vendor`：仅本机依赖，不随仓库发布。

## Compatibility

旧脚本仍可从仓库根环境调用，但路径改为：

```text
compat/2run_pre_wgdi.sh
compat/3blast_to_wgdi.sh
compat/4run_wgdi_different.sh
compat/5run_wgdi_same.sh
compat/6run_wgdi.sh
```

新项目应使用：

```text
scripts/preprocess_complete_species.py
scripts/run_wgd_parallel.py
```

历史同源与总控仍可从 `compat/run_homology.sh`、
`compat/run_all_pipeline.ps1` 和 `compat/Run-WgdiProduction.ps1` 调用。

## Local laboratory directory

本次迁移先在独立 Git 分支完成，避免直接移动 `D:\lab-task\03_code`
的工作目录。验证后若要同步本地，可把旧 `preprocess/` 与 `pipeline/`
移动到备份目录，再把本技能内容检出到 `03_code`；`01_data`、
`02_processed_data`、`04_wgdi`、`05_文献` 和 `06_reports` 不需要移动。
