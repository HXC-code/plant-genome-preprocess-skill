# Changelog

## Layout branch — 2026-12-10

- 将 `03_code/preprocess` 合并到 `scripts/preprocess_complete_species.py`。
- 将 `pipeline/code/src`、`tests`、`tools`、`docs`、`resources` 提升到仓库根。
- 将 `pipeline/scripts/run_wgd_parallel.py` 提升到 `scripts/`。
- 将 `extra_stages` 合并到 `scripts/optional/`。
- 删除重复 `skill-packages/`，使用根 `SKILL.md` 与 `references/`。
- 旧编号脚本移入 `compat/`，不再作为推荐入口。
- 重写 README、Quickstart、Agent Skill、架构和迁移文档。
- 不创建新版本标签，主版本号保持 `3.5.5`。
