---
name: plant-genome-wgdi-pipeline
description: >-
  Plant genome WGD analysis pipeline covering workflow Steps 2, 3, and 4:
  normalize raw genome/annotation files (GFF/GTF/GBFF/FASTA) into validated
  WGDI four-file bundles, run DIAMOND self-comparison and human-selected
  inter-species (A vs B) sequence alignments, and execute WGDI dotplots,
  collinearity, Ks calculation, and peak fitting with three-layer tandem
  cleaning (producing both raw uncleaned .icl.raw and tandem-cleaned .icl.tf).
  Use when preparing plant genome data for WGDI, checking whether a user
  directory has raw or preprocessed data, running self-comparison across all
  species, or running inter-species comparisons for user-chosen pairs.
  触发词：四件套、预处理、WGDI、Ks、点图、共线性、串联重复、自比对、种间比对、
  A vs B、scan 选物种、preprocess-species、inspect、icl.raw、icl.tf。
  Phylogenetic trees, synteny circos plots, and biological WGD dating (Steps 5–8)
  are outside this skill's scope.
---

# Plant Genome WGD Pipeline (Steps 2–4)

Single CLI entry: `python -m pgci_preprocess` (with WGDI launcher `bin/wgdi_entry.py` using `wgdi==0.75` + runtime `wgdi_compat`). Zero hardcoded paths and zero shell-script dependencies. Works both in standalone user directories (`--output-dir`) and in structured lab trees (`--lab-root`).

## Mandatory Interactive Intake Protocol (Read Before Any Action)

External callers store data in unknown locations and formats. **NEVER guess data paths, NEVER run compute commands silently, and NEVER enumerate all inter-species pairs automatically.** Always use the host IDE's interactive prompt/dialog tool (`AskUserQuestion` / `ask_question`, or numbered choices if unavailable) at three checkpoints:

### Checkpoint 1 — Clarify Goal & Paths (Always Ask First)
Prompt the user with multiple-choice / path questions before touching any files:
1. **Target stages**:
   - Step 2 only: Raw genome/annotation -> WGDI 4-file bundle (`preprocess-species`)
   - Steps 3–4 only: DIAMOND + WGDI (dotplot / collinearity / Ks / peaksfit) on existing 4-file bundles
   - Full Steps 2 -> 3 -> 4
   - Environment preflight check only (`doctor --workflow full --env-only`)
2. **Input data path**: exact folder or file path(s) where the user's genome/annotation data lives.
3. **Output directory**: where results should be written (suggest `<input_parent>/wgd_results` if the user has no preference).

### Checkpoint 2 — Read-Only Environment & Data Inspection
Run these two read-only commands first and inspect their JSON output:
```bash
python -m pgci_preprocess doctor --workflow full --env-only --json
python -m pgci_preprocess inspect --path "<user_input_path>" --json
```
- If `doctor` reports missing `diamond` / `muscle` / `yn00` / `perl` / `pal2nal`, or `pandas >= 3`, pause and present the exact fix commands from "Environment Setup" below before continuing.
- If `inspect` reports ambiguous files or misnamed `.txt`/`.md` files, surface them to the user for clarification.

### Checkpoint 3 — Preview & Human Confirmation Dialog (Before Execution)
Present what `inspect` / `wgdi-run --dry-run` found, then pop up confirmation choices:

- **For Step 2 (Preprocessing)**:
  - Confirm species Latin name(s) (`--species "Genus species"`) and optional 3+ letter code (`--code`).
  - Confirm filtering defaults: keep nuclear sequences with `length > 10 Mb OR representative genes > 500`, optional `--exclude-scaffolds`, optional `--require-complete-cds`.
- **For Steps 3–4 (DIAMOND + WGDI) — Self vs Inter-Species Rule**:
  - **Self-comparison (种内自比对)**: runs across **all** discovered species by default. Show the `wgdi-run --dry-run` species list and ask the user to confirm running all species (or narrowing with `--codes`/`--limit`).
  - **Inter-species comparison (种间对比 A vs B)**: **MUST require explicit human selection of specific pairs (`A:B`). NEVER auto-generate all $N(N-1)/2$ pairs.** List the discovered species codes and Latin names, ask the user to select or type exact pairs (e.g. `Ath:Osa`, `Ath:Vvi`) or supply a `pairs.tsv` file, then preview with `wgdi-run ... --pair A:B --dry-run` before running.
  - **Execution parameters**: confirm `--stage` (`dotplot` / `icl` / `all`), tandem cleaning (self-comparison: 3-layer ON by default; inter-species: automatically OFF), and compute resources (`--workers`, `--threads`, `--shards`, `--timeout`; recommend `--timeout 86400` for large polyploid genomes).

## Environment Setup (One-Time)

1. Python >= 3.11:
   ```bash
   pip install -e ".[gbff]"
   pip install -r requirements-wgdi-validated.txt
   ```
   `pandas` MUST be `2.x` (`pandas 3.x` breaks `wgdi==0.75`).
2. External binaries on `PATH` (or via env vars): `diamond` (`DIAMOND`), `muscle` (`WGDI_MUSCLE`), PAML `yn00` (`WGDI_YN00`), `perl` (`WGDI_PERL_BIN`).
3. PAL2NAL v14 (required for `-ks`):
   ```bash
   python tools/install_pal2nal.py
   ```
4. Interpreter resolution order: `WGDI_PYTHON` -> `.wgdi_python` -> current Python. On Windows, prefer conda/system Python over venv stubs for WGDI subprocesses.
5. Verify anytime: `python -m pgci_preprocess doctor --workflow full --env-only`.

## Step 2: Preprocessing (Raw Data -> WGDI 4-File Bundle)

For any user directory or explicit files (supports GFF3/GFF, GTF, GBFF/GenBank, or genome + coding GFF derivation; raw inputs are never modified):

```bash
python -m pgci_preprocess preprocess-species \
  --species "Arabidopsis thaliana" \
  --input-dir "<raw_species_dir>" \
  --output-dir "<processed_dir>"
```

Explicit files can override auto-discovery: `--gff`, `--cds`, `--pep`, `--genome`, `--gbff`, `--code`.
For multi-species project management (`init-project` / `run` / `validate`) or lab workbooks (`prepare-batch --lab-root`), see [references/prepare.md](references/prepare.md).

**Step 2 completion criteria**: `<output-dir>/<Code>/` contains non-empty `{Code}.pep`, `{Code}.cds`, `{Code}.new.gff`, `{Code}.lens`, and `{Code}.qc.json` with `status=OK` (validated by `_validate_bundle`).

## Steps 3 & 4: DIAMOND + WGDI (Self & Inter-Species)

### Discover & Preview (`scan` / `--dry-run`)
```bash
python -m pgci_preprocess scan --data-root "<processed_dir>" --out selection.tsv
python -m pgci_preprocess wgdi-run --manifest selection.tsv --output-dir "<wgd_out>" --dry-run
```
Details on layouts, `--codes`/`--orders`/`--limit`, and scaffold filtering are in [references/scan-and-select.md](references/scan-and-select.md).

### Mode A — Self-Comparison (All Selected Species by Default)
```bash
python -m pgci_preprocess wgdi-run \
  --data-root "<processed_dir>" \
  --output-dir "<wgd_out>" \
  --stage all --workers 4 --threads 4 --shards 4
```
- **Three-layer tandem cleaning (default ON)**: source pair cleaning (`*.blast.tf` for `-d`/`-icl`/`-bi`), early block cleaning before `-ks` (`*.icl.tf`) + blockinfo re-check (`*.bi.tf.csv`), and WGDI internal `--remove-tandem` (`tandem = false`). Flags: `--keep-tandem`, `--no-source-clean`, `--min-block`, `--max-intervening`, `--tandem-length`. Details in [references/tandem-cleaning.md](references/tandem-cleaning.md).
- **Dual collinearity outputs & stage gates**: running `--stage icl`, `--stage ks`, or `--stage all` always generates and publishes **both** `{Code}.icl.raw` (uncleaned raw collinearity) **and** `{Code}.icl.tf` (tandem-cleaned collinearity used for Ks/blockinfo/peaksfit). Available stages: `dotplot`, `icl`, `icl-raw`, `ks`, or `all`. `--stage icl-raw` runs raw-only and must not run concurrently with `ks` for the same species.
- **Completion criteria (11 files under `<output-dir>/<Code>/` or `<lab>/04_wgdi/<Order>/<Code>/`)**: `{Code}.png`, `{Code}.ks`, `{Code}.bi.csv`, `{Code}.bi.tf.csv`, `{Code}.bi.c.csv`, `{Code}.bk.png`, `{Code}.kp.png`, `{Code}.pf.png`, `{Code}.ks_summary.tsv`, `{Code}.icl.raw`, `{Code}.icl.tf`. Verify via:
  ```bash
  python -m pgci_preprocess check-wgdi-outputs --folder "<result_dir>" --prefix "<Code>"
  ```

### Mode B — Inter-Species Comparison (Human-Selected Pairs Only)
Run only after the user explicitly chooses pairs (`A:B` or a two-column `pairs.tsv`):
```bash
# Preview human-selected pairs first
python -m pgci_preprocess wgdi-run --data-root "<processed_dir>" --pair Ath:Osa --pair Ath:Vvi --dry-run

# Execute selected pairs (or use --pairs-file pairs.tsv)
python -m pgci_preprocess wgdi-run \
  --data-root "<processed_dir>" \
  --output-dir "<wgd_out>" \
  --pair Ath:Osa \
  --stage all --workers 2 --threads 4 --shards 4
```
- Tandem cleaning is automatically disabled (`tandem = true`) for inter-species pairs; concatenated `{A}_vs_{B}.{cds,pep}` require disjoint gene IDs across species (satisfied by Step 2 outputs).
- **Completion criteria (9 files under `<output-dir>/pairs/<A>_vs_<B>/`)**: `{P}.png`, `{P}.icl`, `{P}.ks`, `{P}.bi.csv`, `{P}.bi.c.csv`, `{P}.bk.png`, `{P}.kp.png`, `{P}.pf.png`, `{P}.ks_summary.tsv`. Verify via:
  ```bash
  python -m pgci_preprocess check-wgdi-outputs --folder "<output-dir>/pairs/<P>" --prefix "<P>" --inter-species
  ```

### Performance & Resume Rules
- Fingerprint reuse (`*.scope.json`) skips stages only when package version, tandem flags, input `size:mtime_ns`, and published SHA-256 all match. Use `--force` to recompute.
- Windows `-ks` invokes `cmd.exe` per gene pair; `build_env` keeps `System32` on `PATH` to avoid 40x AutoRun slowdowns. For large polyploids, increase `--timeout` (e.g. `86400`).

## Verification & References

```bash
python -m pytest tests -q
```

- Preprocessing rules & project mode: [references/prepare.md](references/prepare.md)
- Data discovery & manifest contract: [references/scan-and-select.md](references/scan-and-select.md)
- Tandem repeat three-layer cleaning: [references/tandem-cleaning.md](references/tandem-cleaning.md)
- WGDI four-file format contract: [references/wgdi-input-contract.md](references/wgdi-input-contract.md)
- Validation rules: [references/validation-rules.md](references/validation-rules.md)

## Scope Boundaries

- Steps 5–8 (phylogenetic trees, multi-collinearity lists, circos plots, WGD dating, and biological peak interpretation) are out of scope.
