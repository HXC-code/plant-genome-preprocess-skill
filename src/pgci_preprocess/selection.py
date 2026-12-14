from __future__ import annotations

import re
from collections import Counter

from pgci_preprocess.models import Candidate, Region, SequenceSelection

DIGIT_RE = re.compile(r"(\d+)")


def natural_key(value: str) -> tuple[tuple[int, object], ...]:
    """Sort key that compares digit runs numerically and text case-insensitively.

    Each element carries an explicit type tag so mixed names such as ``chr1``
    and ``chrX`` never compare an ``int`` with a ``str`` (which raises
    ``TypeError`` on Python 3).
    """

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


#: 名字里带 scaffold / contig 之类字样的序列，默认视为非染色体级。
SCAFFOLD_NAME_RE = re.compile(
    r"(?:^|[^a-z])(?:scaffold|scaf|contig|ctg|unitig|supercontig|tig|node)(?:[^a-z]|$)",
    re.I,
)


def has_chromosome_marker(region: Region) -> bool:
    """该序列在注释里是否被明确标成染色体。

    两种来源：region 行带 ``chromosome=`` 属性（NCBI 的 ``CM…`` 序列），
    或 ``genome=chromosome``。scaffold 一般两者都没有。
    """

    chromosome = region.chromosome.casefold()
    if chromosome not in {"", ".", "unknown", "na", "n/a"}:
        return True
    return region.genome_type == "chromosome"


def scaffold_sequences(regions: dict[str, Region], candidates) -> set[str]:
    """从候选序列里挑出 scaffold 级的。

    判定顺序：

    1. 有染色体标记 —— 不是 scaffold（标记优先于命名）；
    2. seqid 形如 scaffold/contig/node —— 是 scaffold；
    3. 其余含眛序列：**只要该物种存在任何一个带染色体标记的序列**，就按 NCBI
       习惯把它们当作 scaffold（只有染色体才带标记）；若整份注释一个标记也没有，
       则全部保留，避免把无标记的染色体级组装误删干净。
    """

    candidates = [seqid for seqid in candidates if seqid in regions]
    # 注释里只要出现过染色体标记，就按 NCBI 习惯把没有标记的序列都当成 scaffold。
    assembly_marked = any(has_chromosome_marker(region) for region in regions.values())
    return {
        seqid
        for seqid in candidates
        if not has_chromosome_marker(regions[seqid])
        and (assembly_marked or SCAFFOLD_NAME_RE.search(seqid))
    }


def select_analysis_sequences(
    regions: dict[str, Region],
    gene_counts: Counter[str],
    min_genes: int,
    target_coverage: float,
    max_sequences: int,
    min_length_bp: int = 10_000_000,
    exclude_scaffolds: bool = False,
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
    # 点图 / Ks 图只需要染色体级序列；scaffold 即使够长也不参与。
    excluded_scaffolds = scaffold_sequences(regions, eligible) if exclude_scaffolds else set()
    if excluded_scaffolds:
        eligible = {
            seqid: count
            for seqid, count in eligible.items()
            if seqid not in excluded_scaffolds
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
        len(eligible) + len(excluded_scaffolds),
        len(excluded_scaffolds),
    )

