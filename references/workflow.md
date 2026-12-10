# Workflow

## Laboratory layout

```text
01_data/
02_processed_data/
03_code/          # this repository
04_wgdi/
05_文献/
06_reports/
```

The experiment root is identified by the presence of `01_data` and
`02_processed_data`. Do not infer it from a fixed parent depth.

## Stage 1: audited preprocessing

```bash
python scripts/preprocess_complete_species.py
```

Audit mode does not write derived files. `--process` creates or repairs:

```text
02_processed_data/<order>/<code>/
├── <code>.pep
├── <code>.cds
├── <code>.new.gff
├── <code>.lens
├── <code>.qc.json
└── <code>.qc_record.md
```

The sequence contract is:

1. one representative transcript per gene;
2. longest protein, then longest CDS, then stable IDs;
3. non-organelle sequence length > 10 Mb OR representative genes > 500;
4. one-to-one GFF/CDS/PEP IDs;
5. phase-aware CDS splicing.

## Stage 2: within-species comparison

```bash
python scripts/run_wgd_parallel.py --dry-run
python scripts/run_wgd_parallel.py --stage all --workers 4 --threads 3
```

The script writes:

```text
04_wgdi/<order>/<code>/
├── <code>.png
├── <code>.ks
├── <code>.bi.csv
├── <code>.bi.tf.csv
├── <code>.kp.png
├── <code>.pf.png
└── <code>.ks_summary.tsv
```

Dotplot and Ks stages are independent and resumable.

## Stage 3: between-species homology

```bash
bash compat/run_homology.sh
```

The legacy interface remains available under `compat/`; new work should call the
stable Python scripts under `scripts/`.

## Boundaries

The code verifies structure, provenance and execution artifacts. It does not
prove assembly completeness, annotation correctness, BUSCO completeness, or
biological WGD conclusions; those require separate QC and scientific review.
