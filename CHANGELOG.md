# Changelog

## 4.2.1 — 2026-12-14

- **Python 3.11–3.13 validated runtime (`requirements-wgdi-validated.txt`)**: Relaxed exact Python 3.12+ pins (`numpy==2.4.6`, etc.) to `>=1.26,<3.0` / compatible ranges while keeping `wgdi==0.75` and `pandas>=2.0,<3.0` strictly locked.
- **Flat-layout `install_pal2nal.py` fix**: Added `default_output_dir()` so default output resolves inside the cloned repository (`<repo>/external/pal2nal.v14`) in flat skill installs as well as nested layouts.
- **MUSCLE v5 preflight check in `doctor`**: Added `muscle_v5` probe failing clearly if legacy MUSCLE v3 (`-in/-out`) is installed instead of MUSCLE v5 (`-align/-output`), plus layout-neutral PAL2NAL install hint.
- **Real 2-species E2E smoke verification**: Verified standalone `--data-root` + `--output-dir` execution for both self-comparison (`Hcr`, `Png` 11-file outputs incl. dual `.icl.raw`/`.icl.tf`) and human-selected inter-species (`--pair Hcr:Shs`, 9-file outputs incl. real DIAMOND/MUSCLE/yn00 Ks & peaksfit).
- **Docs & onboarding polish**: Updated Chinese `README.md` & `SKILL.md` with cross-platform `bash` blocks, copy-pasteable `conda` setup command, skill folder target naming (`plant-genome-wgdi-pipeline`), flat-layout `CONTRIBUTING.md`, and cleanup of residual internal examples in `docs/`.

## 4.2.0 — 2026-12-14

- **Unified single-CLI architecture (v4.0–4.2)**: Consolidated preprocessing, `scan`, `wgdi-run`, `dotplot`, `ks`, `prepare-batch`, and three-layer tandem cleaning into `python -m pgci_preprocess`, retiring all shell scripts (`compat/`) and vendor WGDI trees (`wgdi==0.75` + `wgdi_compat`).
- **Mandatory interactive AI intake**: Rewrote `SKILL.md` to require path/stage confirmation, read-only `doctor --env-only` + `inspect` preflight checks, and explicit human selection before running.
- **Standalone user commands**: Added `inspect` (read-only raw/bundle directory classifier) and `preprocess-species` (single-species GFF/GTF/GBFF/genome+GFF -> validated 4-file bundle without needing a project scaffold or workbook), plus `--output-dir` / `--work-dir` for `wgdi-run`.
- **Dual `.icl.raw` + `.icl.tf` outputs & 3-layer tandem cleaning**: Running `--stage icl`, `ks`, or `all` always generates and publishes both raw uncleaned `{Code}.icl.raw` and tandem-cleaned `{Code}.icl.tf`, with `{Code}.blast.tf` feeding dotplots/collinearity and `{Code}.bi.tf.csv` feeding `correspondence`, `blockks`, `kspeaks`, and `peaksfit`.
- **Human-selected inter-species comparison (`A vs B`)**: Added `--pair CODE1:CODE2` and `--pairs-file pairs.tsv` (no automatic all-pairs enumeration; self-comparison continues to run all species by default), publishing 9 verified outputs to `pairs/<A>_vs_<B>/`.
- **Bug fixes & portability**: Fixed `batch_driver` lazy `openpyxl` import and non-lab imports, modernized `doctor --env-only` (`pandas 2.x`, PAL2NAL, `wgdi_entry.py`, no `bash` requirement), fixed `wgdi-run` non-zero exit codes, `--manifest` mutual exclusion, abbreviated Latin plot labels (`O. sativa`), and `shell=False` in `wgdi_compat.ks_align`.

## Layout branch — 2026-12-10

- 将 `03_code/preprocess` 合并到 `scripts/preprocess_complete_species.py`。
- 将 `pipeline/code/src`、`tests`、`tools`、`docs`、`resources` 提升到仓库根。
- 将 `pipeline/scripts/run_wgd_parallel.py` 提升到 `scripts/`。
- 将 `extra_stages` 合并到 `scripts/optional/`。
- 删除重复 `skill-packages/`，使用根 `SKILL.md` 与 `references/`。
- 旧编号脚本移入 `compat/`，不再作为推荐入口。
- 重写 README、Quickstart、Agent Skill、架构和迁移文档。
- 不创建新版本标签，主版本号保持 `3.5.5`。
