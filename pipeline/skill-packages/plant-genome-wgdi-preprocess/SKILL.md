---
name: plant-genome-wgdi-preprocess
description: >-
  Standardize NCBI GFF3, CDS FASTA, and protein FASTA into a reproducible
  one-gene-one-transcript WGDI bundle with unique IDs, lens files, validation
  reports, and manifests. Use when preparing plant genome annotations for
  BLAST/WGDI, validating existing WGDI inputs, or safely reprocessing batches
  of plant genomes. This skill ends before BLAST and WGDI execution.
---

# Plant Genome WGDI Preprocess

Use this skill for stage-1 annotation normalization and stage-2 preprocessing:
raw NCBI-style GFF3/CDS/PEP to validated WGDI-ready files.

Species analysis codes come from `resources/species_abbreviations.tsv`
(`show_id -> globally unique abbreviation`, e.g. `2720 -> Lcu`). Keep
`show_id` as the internal key. Accept legacy `s2720` only as an alias.

## Required input

The target data root must contain:

```text
data/downloads/{show_id}_{Order}_{Family}({Species})/
resources/download_inventory.tsv
resources/species_abbreviations.tsv
```

Each validated species ends with GFF, CDS, and protein roles. GTF, GBFF and
genome+GFF may be converted or extracted during `prepare`. gzip, bzip2, xz and
single-member ZIP inputs are supported.

Never modify or delete files under `data/downloads`.

## Primary workflow

1. Inspect `resources/download_inventory.tsv` and preserve its exact columns.
2. Run one representative species before a full batch.
3. Read `resources/stage_preprocess_v2_summary.tsv` and per-species QC.
4. Inspect rejection reasons before trusting a `wgdi_ready=yes` result.
5. Run manifest-driven validation as a hard gate.

Use the bundled pipeline:

```bash
bash scripts/run_pipeline.sh /absolute/path/to/plant-genome-resources \
  --species Cru \
  --expected-count 20
```

Without `--species`, all inventory species are processed.

`--species` accepts `996`, `s996`, or `Cru`. New analysis directories and
WGDI/BLAST labels use `Cru`; old `s996` outputs remain readable.

For a project that still uses root `s<show_id>` compatibility links:

```bash
bash scripts/run_pipeline.sh /absolute/path/to/plant-genome-resources \
  --refresh-links \
  --expected-count 20
```

Without `--refresh-links`, only canonical `analysis_v2` data is validated.

## Direct commands

```bash
python scripts/preprocess.py \
  --project-root /absolute/path/to/plant-genome-resources \
  --species 996

python scripts/validate_dataset.py \
  --project-root /absolute/path/to/plant-genome-resources \
  --expected-count 20
```

Use `--skip-hashes` only for a quick structural check. Use the default hash
check for a release or BLAST gate.

## Output contract

Default preprocessing writes exactly one four-file WGDI bundle per species and
nothing else:

```text
analysis_v2/{code}/{code}.cds
analysis_v2/{code}/{code}.pep
analysis_v2/{code}/{code}.new.gff
analysis_v2/{code}/{code}.lens
```

Reports are opt-in with `--write-reports`. Only then may these audit files be
created:

```text
clean_v2/{code}/{code}.gene_map.tsv
clean_v2/{code}/{code}.chr_map.tsv
clean_v2/{code}/{code}.rejected.tsv

analysis_v2/{code}/{code}.qc.json
analysis_v2/{code}/{code}.all.cds.fa
analysis_v2/{code}/{code}.all.pep.fa
analysis_v2/{code}/{code}.all.gff
analysis_v2/{code}/{code}.all.lens
analysis_v2/{code}/{code}.gene_map.tsv
analysis_v2/{code}/{code}.chr_map.tsv
```

Default runs do not write `clean_v2`, QC JSON, full `.all.*` bundles, mapping
tables, rejected tables, summaries, indexes or checksum manifests.

The four WGDI files must be used as a set:

```text
{code}.cds
{code}.pep
{code}.new.gff
{code}.lens
```

Do not combine a filtered GFF with unfiltered CDS/PEP files.

## Sequence filtering rules

A non-organelle sequence enters the WGDI bundle only when it satisfies at
least one of these criteria (strictly greater than, OR-combined):

- chromosome length > 10,000,000 bp (10 Mb) — lens column 2;
- representative gene count > 500 — lens column 3.

Organelles are always excluded, regardless of length or gene count. The
filter is hard: primary-chromosome markers and gene-coverage fallback never
re-admit a sequence that fails both criteria. When more sequences qualify
than `--max-sequences` allows, the top sequences by gene count are kept.

Tune the thresholds with `--min-length-bp-per-sequence` (default 10000000)
and `--min-genes-per-sequence` (default 500). Setting
`--min-genes-per-sequence 0` keeps every non-organelle sequence that carries
at least one gene; reserve this for explicitly audited fragmented assemblies.

`--coverage` (default 0.90) is the retention bar for `wgdi_ready=yes`: it is
the fraction of all non-organelle representative genes that survive into the
WGDI set. A bundle below the bar but at or above 50% is `marginal`; below 50%
is `no`. `--max-sequences` (default 200) caps every species and truncation is
reported as `truncated=true` with `eligible_sequences` in QC.

The lens file is self-describing: column 2 is the sequence length in bp and
column 3 is the representative gene count, so any downstream consumer can
re-apply the same rule directly from `{code}.lens`.

## Non-negotiable rules

- One gene has one representative transcript.
- Select the longest translation-compatible protein.
- Reject internal stops, non-multiple-of-three CDS, empty sequences,
  invalid alphabets, and translation mismatches.
- Exclude organelles from WGDI input.
- Keep only non-organelle sequences longer than 10 Mb or carrying more than
  500 representative genes (strict OR rule; see Sequence filtering rules).
- Reject multiple nuclear taxon IDs.
- Preserve source gene, transcript, and protein IDs in optional mapping files.
- Make gene IDs unique across species.
- Write staged outputs; never mutate raw input.
- Fail closed when the manifest is empty, incomplete, stale, or missing.

## References

- Read [references/workflow.md](references/workflow.md) for the complete stage
  sequence and scaling guidance.
- Read [references/wgdi-input-contract.md](references/wgdi-input-contract.md)
  before changing GFF, lens, CDS, or PEP formatting.
- Read [references/validation-rules.md](references/validation-rules.md) before
  changing acceptance behavior.
- Read [references/pdf-to-pipeline-mapping.md](references/pdf-to-pipeline-mapping.md)
  when comparing this implementation with the original manual `1.py`-`7.py`
  workflow.

## Limits

This skill does not run BLAST, WGDI collinearity, Ks, phylogenetic trees, or
WGD event inference. It prepares and validates their inputs.

