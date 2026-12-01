from __future__ import annotations

import re
from collections import Counter

from pgci_preprocess.models import Candidate, Region, SequenceSelection

DIGIT_RE = re.compile(r"(\d+)")


def natural_key(value: str) -> tuple[object, ...]:
    return tuple(int(part) if part.isdigit() else part.casefold() for part in DIGIT_RE.split(value))


def region_sort_key(region: Region) -> tuple[object, ...]:
    chromosome = region.chromosome
    if chromosome.casefold() not in {"", ".", "unknown", "na", "n/a"}:
        return (0, *natural_key(chromosome), *natural_key(region.seqid))
    return (1, *natural_key(region.seqid))


def choose_representative(candidates: list[Candidate]) -> Candidate:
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


def select_analysis_sequences(
    regions: dict[str, Region],
    gene_counts: Counter[str],
    min_genes: int,
    target_coverage: float,
    max_sequences: int,
    min_length_bp: int = 10_000_000,
) -> SequenceSelection:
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

    # A sequence enters the WGDI set only when its length is strictly above
    # min_length_bp (lens column 2, default 10 Mb) OR its representative gene
    # count is strictly above min_genes (lens column 3, default 500).  This is
    # a hard filter: primary-chromosome markers and coverage fallback must not
    # re-admit short, gene-poor records, because those distort chromosome-level
    # synteny plots.  Organelles stay excluded regardless of length.
    eligible = {
        seqid: count
        for seqid, count in gene_counts.items()
        if count > 0
        and seqid in regions
        and not regions[seqid].is_organelle
        and (regions[seqid].length > min_length_bp or count > min_genes)
    }
    ordered = sorted(
        eligible.items(),
        key=lambda item: (-item[1], *natural_key(item[0])),
    )
    keep = {seqid for seqid, _count in ordered[:max_sequences]}
    selected = sum(eligible[seqid] for seqid in keep)
    ratio = selected / total

    # ``target_coverage`` is the retention bar for wgdi_ready=yes: a bundle that
    # drops more genes than this is not a faithful representation of the
    # annotation, even when every retained sequence passes the hard filter.
    # The marginal band stays at 50% unless the caller asks for less.
    marginal_threshold = min(0.5, target_coverage)
    if ratio >= target_coverage and len(keep) <= max_sequences:
        ready = "yes"
    elif ratio >= marginal_threshold:
        ready = "marginal"
    else:
        ready = "no"
    return SequenceSelection(
        keep,
        "length_or_gene_threshold",
        selected,
        total,
        round(ratio, 4),
        ready,
        len(eligible),
    )

