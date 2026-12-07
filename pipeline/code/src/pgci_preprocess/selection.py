from __future__ import annotations

import re
from collections import Counter

from pgci_preprocess.models import Candidate, Region, SequenceSelection

DIGIT_RE = re.compile(r"(\d+)")


def natural_key(value: str) -> tuple[tuple[int, object], ...]:
    """Sort digit runs numerically and text case-insensitively."""

    return tuple(
        (0, int(part)) if part.isdigit() else (1, part.casefold())
        for part in DIGIT_RE.split(value)
    )


def region_sort_key(region: Region) -> tuple[object, ...]:
    chromosome = region.chromosome
    if chromosome.casefold() not in {"", ".", "unknown", "na", "n/a"}:
        return (0, *natural_key(chromosome), *natural_key(region.seqid))
    return (1, *natural_key(region.seqid))


def choose_representative(candidates: list[Candidate]) -> Candidate:
    """Choose the longest protein, then the longest CDS, then stable IDs."""

    if not candidates:
        raise ValueError("candidates must not be empty")
    return min(
        candidates,
        key=lambda candidate: (
            -candidate.protein_length,
            -candidate.cds_length,
            candidate.source_transcript_id,
            candidate.source_protein_id,
        ),
    )


#: Sequence names that conventionally denote non-chromosome assemblies.
SCAFFOLD_NAME_RE = re.compile(
    r"(?:^|[^a-z])(?:scaffold|scaf|contig|ctg|unitig|supercontig|tig|node)(?:[^a-z]|$)",
    re.I,
)


def has_chromosome_marker(region: Region) -> bool:
    """Return whether the annotation explicitly marks a chromosome."""

    chromosome = region.chromosome.casefold()
    if chromosome not in {"", ".", "unknown", "na", "n/a"}:
        return True
    return region.genome_type == "chromosome"


def scaffold_sequences(
    regions: dict[str, Region],
    candidates,
) -> set[str]:
    """Return scaffold/contig-level sequence IDs from ``candidates``.

    A chromosome marker wins over a scaffold-like name.  Once an assembly has
    any marked chromosome, unmarked records are treated as scaffolds following
    the common NCBI convention.  An assembly with no markers keeps numeric or
    otherwise anonymous records instead of being filtered to an empty set.
    """

    candidate_ids = [seqid for seqid in candidates if seqid in regions]
    assembly_marked = any(
        has_chromosome_marker(region) for region in regions.values()
    )
    return {
        seqid
        for seqid in candidate_ids
        if not has_chromosome_marker(regions[seqid])
        and (
            assembly_marked
            or SCAFFOLD_NAME_RE.search(seqid)
        )
    }


def select_analysis_sequences(
    regions: dict[str, Region],
    gene_counts: Counter[str],
    min_genes: int,
    target_coverage: float,
    max_sequences: int,
    min_genes_per_chromosome: int = 0,
    sequence_mode: str = "adaptive",
    min_length_bp: int = 10_000_000,
    exclude_scaffolds: bool = False,
) -> SequenceSelection:
    if sequence_mode not in {"adaptive", "chromosomes"}:
        raise ValueError(f"unknown sequence_mode: {sequence_mode}")
    if not 0 < target_coverage <= 1:
        raise ValueError(
            f"target_coverage must be in (0, 1], got {target_coverage!r}"
        )
    total = sum(
        count
        for seqid, count in gene_counts.items()
        if seqid in regions and not regions[seqid].is_organelle
    )
    if total == 0:
        return SequenceSelection(set(), "empty", 0, 0, 0.0, "no")

    # A sequence enters WGDI only when it is longer than ``min_length_bp`` OR
    # carries more than ``min_genes`` representative genes.  This hard filter
    # cannot be bypassed by either sequence mode.
    eligible = {
        seqid: count
        for seqid, count in gene_counts.items()
        if count > 0
        and seqid in regions
        and not regions[seqid].is_organelle
        and (
            regions[seqid].length > min_length_bp
            or count > min_genes
        )
    }
    excluded_scaffolds = (
        scaffold_sequences(regions, eligible)
        if exclude_scaffolds
        else set()
    )
    eligible = {
        seqid: count
        for seqid, count in eligible.items()
        if seqid not in excluded_scaffolds
    }
    if sequence_mode == "chromosomes":
        # The SOP chromosome mode is an additional restriction.
        eligible = {
            seqid: count
            for seqid, count in eligible.items()
            if regions[seqid].is_primary
        }
        mode = "chromosomes_only"
    else:
        mode = "length_or_gene_threshold"

    eligible_sequences = len(eligible) + len(excluded_scaffolds)
    ordered = sorted(
        eligible.items(),
        key=lambda item: (-item[1], *natural_key(item[0])),
    )
    keep = {seqid for seqid, _count in ordered[:max_sequences]}

    # Preserve the upstream final gene-count floor.
    below_floor: set[str] = set()
    if min_genes_per_chromosome > 0:
        below_floor = {
            seqid
            for seqid in keep
            if gene_counts.get(seqid, 0) < min_genes_per_chromosome
        }
        keep = keep - below_floor

    selected_genes = sum(gene_counts.get(seqid, 0) for seqid in keep)
    ratio = selected_genes / total if total else 0.0
    marginal_threshold = min(0.5, target_coverage)
    if ratio >= target_coverage and len(keep) <= max_sequences:
        ready = "yes"
    elif ratio >= marginal_threshold:
        ready = "marginal"
    else:
        ready = "no"
    return SequenceSelection(
        keep,
        mode,
        selected_genes,
        total,
        round(ratio, 4),
        ready,
        eligible_sequences,
        below_floor,
        len(excluded_scaffolds),
    )
