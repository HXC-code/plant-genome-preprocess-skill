# Data Validation Guide

> **4.0.0 更新**：不再需要 Git Bash。校验统一走
> `python -m pgci_preprocess validate --project-root <root>`；
> 下文 `.sh` 调用为历史写法。

## Prerequisites

- Python ≥ 3.11（`pip install -e code` 后任意目录可用）
- Canonical data root containing `data/downloads` and
  `resources/download_inventory.tsv`

## Fresh preprocessing

When derived outputs are absent:

```powershell
cd C:\path\to\my-genome-project

& 'D:\Git\bin\bash.exe' '.\0check_data.sh' `
  --preprocess `
  --refresh-links `
  --expected-count 20
```

This runs:

```text
0check_data.sh
→ Python preprocessing
→ manifest validation and SHA-256 checks
→ compatibility-link checks
→ data-validation-report.tsv
```

## Existing output validation

```powershell
& 'D:\Git\bin\bash.exe' '.\0check_data.sh' --expected-count 20
```

Without legacy `s<show_id>` directories:

```powershell
& 'D:\Git\bin\bash.exe' '.\0check_data.sh' `
  --no-compat-links `
  --expected-count 20
```

## Incremental preprocessing

```powershell
& 'D:\Git\bin\bash.exe' '.\0check_data.sh' `
  --preprocess `
  --species 996 `
  --refresh-links `
  --expected-count 20
```

Incremental runs preserve manifest and summary rows for unselected species.

## Output layers

```text
data/downloads/    immutable raw input
resources/         inventory, manifests, QC, hashes
clean_v2/          representative-transcript mappings and rejection reasons
analysis_v2/       canonical CDS/PEP/GFF/lens files
results/           future BLAST/WGDI analysis output
```

Standardized data shares the project root with raw data but is not written
inside individual raw species directories.

## Four-piece lab layout

When the project uses `01_data` + `02_processed_data/<Code>` (the current lab
tree), `0check_data.sh` and the index-driven `validate` do not apply. Use:

```powershell
python -m pgci_preprocess validate-bundles --root <workspace>/02_processed_data
python -m pgci_preprocess readiness --project-root <workflow> `
  --data-root <workspace>/02_processed_data --species Aai
```

`run_homology.sh` discovers the data root from `PREPARED_DATA_ROOT` or
`../../02_processed_data` and passes `--data-root` automatically. A bundle
produced without the report layer can be given a minimal QC record with the
lab driver (`preprocess_complete_species.py` backfills one on its next audit
run); the record is `marginal` because the original retention ratio is not
reconstructible from four files.

