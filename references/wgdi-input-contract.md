# WGDI Input Contract

## Simplified GFF

Each line is tab-separated:

```text
sequence_id  gene_id  start  end  strand  order  source_gene_id
```

Requirements:

- `sequence_id` is a simplified integer for this skill's output.
- `gene_id` is globally unique across the processed species set.
- `start` and `end` are positive integers and `start <= end`.
- `strand` is `+` or `-`.
- `order` starts at 1 and is contiguous within each sequence.
- Rows are sorted by sequence ID, start, and order.
- The seventh source ID column is ignored by WGDI but retained for provenance.

This is not normal nine-column GFF3.

## Lens

```text
sequence_id  sequence_length_bp  representative_gene_count
```

Column 2 is the chromosome/sequence length in bp; column 3 is the number of
representative genes carried by that sequence.

Requirements:

- one unique row per sequence;
- positive integer length and gene count;
- gene count equals the number of GFF rows for that sequence;
- all gene ends are within the sequence length;
- every row passes the sequence filter: length > 10,000,000 bp OR gene
  count > 500 (strict, OR-combined; organelles excluded);
- a species is only `wgdi_ready=yes` when the retained gene fraction reaches
  the configured coverage target (default 0.90).

## CDS FASTA

- Nucleotide FASTA keyed by representative gene ID.
- IDs match the GFF gene IDs exactly.
- Allowed IUPAC nucleotide alphabet is enforced by validation.
- No duplicate or empty records.

## Protein FASTA

- Protein FASTA keyed by representative gene ID.
- IDs match the GFF and CDS IDs exactly.
- No duplicate or empty records.
- Internal stops are rejected during preprocessing.

## CDS derivation from genome + GFF

When CDS/PEP are derived by splicing a genome FASTA against a coding GFF, two
backends exist and both must produce identical, frame-correct output:

- the built-in extractor (default; streams compressed inputs, no external tool);
- gffread (`--extract-backend gffread`), which is optional, may live only inside
  WSL, and needs plain seekable inputs staged to disk.

Either way, segments are concatenated in transcription order and the annotated
`phase` of the 5'-most segment is trimmed off (`+` strand from `start`, `-`
strand from `end`). Ignoring phase shifts the reading frame and silently drops
every transcript whose first segment is 5'-partial. QC reports
`cds_trimmed_partial_phase` and `cds_shorter_than_phase`.

gffread output is rejected unless at least 95% of its CDS records are a multiple
of three and translate to the emitted protein. A wrong reading frame would
otherwise remove most genes without an error.

GFF structures without CDS rows (`simplified5`, `gene_span`) cannot be used
for derivation; supply explicit CDS/PEP or a GBFF record instead.

## BLAST output for the next stage

WGDI expects tab-separated BLAST outfmt 6 with at least:

```text
query_id
subject_id
pident
length
mismatch
gapopen
qstart
qend
sstart
send
evalue
bitscore
```

No header row. Query and subject IDs must exist in the selected WGDI bundle.

