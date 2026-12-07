# Data Validation Guide

## Prerequisites

- Git Bash at `D:\Git\bin\bash.exe`
- Python available as `python`, or set `PYTHON`
- Canonical data root containing species folders directly under `data/`
  (legacy `data/downloads/` is still read) and
  `resources/download_inventory.tsv`

Do not run the `.sh` file directly from Windows PowerShell. Invoke Git Bash.

## Fresh preprocessing

When derived outputs are absent:

```powershell
cd C:\path\to\HXC-Project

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

Preprocessing uses a strict OR rule: a non-organelle sequence is eligible only
when its length is greater than 10,000,000 bp or its representative gene count
is greater than 500. The sequence mode can narrow this set to primary
chromosomes, but cannot re-admit a sequence that fails both tests. The default
`--coverage 0.90` is the retention bar for `wgdi_ready=yes`; QC records
`eligible_sequences`, `kept_sequences` and `truncated`.

CDS derivation applies GFF phase to the 5'-most segment and skips CDS rows with
unknown strand after counting them. `--require-complete-cds` additionally
requires a start codon and terminal stop codon. File discovery is content-led;
use `misnamed-data` to report data stored under a misleading `.txt`/`.md`
suffix.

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
data/              immutable raw input; one folder per species
resources/         inventory, index, registry, QC, adjudications
wgdi_input/       canonical CDS/PEP/GFF/lens plus all traceability files
                   (gene_map, chr_map, chromosome_map, removed_list, qc)
results/           future BLAST/WGDI analysis output
```

Single-layer layout: no `clean_v2` is written; legacy projects' `clean_v2`
remains readable and can be deleted after a re-run.

No per-file SHA-256 manifest is written any more; input provenance stays in
each species' `*.qc.json` (`inputs` section).

Standardized data shares the project root with raw data but is not written
inside individual raw species directories.

