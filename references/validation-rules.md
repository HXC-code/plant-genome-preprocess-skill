# Validation Rules

## Fail-closed checks

- index and hash manifest exist and are non-empty;
- expected species count matches;
- species codes are unique;
- all four files exist and are non-empty;
- GFF has exactly seven columns;
- sequence IDs are integers and gene IDs are unique;
- strand is `+` or `-`;
- coordinates and order are integers;
- coordinates are positive and sorted;
- order is contiguous from 1 per sequence;
- lens has exactly three columns and unique sequence IDs;
- lens length and gene count are positive;
- coordinates do not exceed lens length;
- lens and GFF sequence sets/gene counts agree;
- GFF, CDS, and PEP ID sets are identical;
- FASTA headers are unique;
- FASTA sequences are non-empty and use allowed alphabets;
- gene IDs are globally unique across species;
- QC JSON exists with `status=OK` and matching code;
- SHA-256 of the four files matches the recorded manifest.

## Sequence filtering (preprocessing acceptance)

The filtered four-file bundle must contain only non-organelle sequences that
pass the OR rule:

- lens column 2 (sequence length in bp) > 10,000,000; or
- lens column 3 (representative gene count) > 500.

Both comparisons are strict. Organelles are excluded regardless of size.
Primary-chromosome markers and coverage fallback must not re-admit sequences
that fail both criteria. Explicit exceptions for audited fragmented assemblies
must be opt-in and documented per species; they never relax the rule for other
species.

`wgdi_ready` is a retention gate, not just metadata: `yes` requires the
retained gene fraction to reach `--coverage` (default 0.90), `marginal` 50%,
`no` below that. `--max-sequences` (default 200) applies to every species and
sets `truncated=true` with `eligible_sequences` when it bites.

Structural validation does not re-check these thresholds. When auditing an
existing bundle, re-apply the rule directly from the lens file.

## Optional compatibility checks

When legacy BLAST scripts need root `s<show_id>` directories:

- each compatibility file must exist;
- it must be a hardlink to or have identical content with `analysis_v2`;
- unexpected stale `s<digits>` directories fail validation.

Use `--refresh-links` to recreate compatibility files from the canonical index.
Use `--no-compat-links` for manifest-only projects targeting thousands of
species.

## What validation does not prove

The validator verifies preprocessing structure and integrity. It does not prove:

- assembly completeness;
- absence of biological contamination;
- annotation correctness;
- BUSCO completeness;
- suitability for a particular phylogenetic or WGD question.

Those require separate biological QC and scientific review.

