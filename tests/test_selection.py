from __future__ import annotations

from collections import Counter

import pytest

from pgci_preprocess.models import Candidate, Region
from pgci_preprocess.selection import choose_representative, select_analysis_sequences


def _candidate(transcript: str, protein_length: int, cds_length: int) -> Candidate:
    return Candidate(
        source_gene_id="G",
        source_gene_name="G",
        gene_biotype="protein_coding",
        source_transcript_id=transcript,
        source_protein_id=transcript + "-P",
        seqid="chr1",
        start=1,
        end=100,
        strand="+",
        cds_length=cds_length,
        protein_length=protein_length,
        translation_exact=True,
        translation_mismatches=0,
    )


def test_representative_is_deterministic_and_prefers_longest_protein() -> None:
    chosen = choose_representative(
        [
            _candidate("T3", 10, 33),
            _candidate("T1", 20, 60),
            _candidate("T2", 20, 63),
        ]
    )
    assert chosen.source_transcript_id == "T2"


def _region(seqid: str, *, primary: bool, organelle: bool = False, length: int = 1000) -> Region:
    return Region(
        seqid=seqid,
        length=length,
        genome_type="mitochondrion" if organelle else ("chromosome" if primary else "genomic"),
        chromosome="1" if primary else "",
        taxon_id="1",
        source_order=0,
        is_primary=primary,
    )


@pytest.mark.parametrize(
    ("regions", "counts", "expected"),
    [
        # 基因数严格大于阈值：100 保留、99 丢弃；细胞器永不参与
        (
            {"keep": _region("keep", primary=True), "drop": _region("drop", primary=False),
             "mt": _region("mt", primary=False, organelle=True)},
            {"keep": 501, "drop": 500, "mt": 20},
            {"keep"},
        ),
        # 只看长度时：> 10 Mb 保留，= 10 Mb 丢弃（基因数也很少）
        (
            {"long": _region("long", primary=False, length=10_000_001),
             "short": _region("short", primary=False, length=10_000_000)},
            {"long": 10, "short": 10},
            {"long"},
        ),
        # 两个阈值都严格：等于一律不算
        (
            {"at_len": _region("at_len", primary=False, length=10_000_000),
             "over_len": _region("over_len", primary=False, length=10_000_001),
             "at_genes": _region("at_genes", primary=False),
             "over_genes": _region("over_genes", primary=False)},
            {"at_len": 10, "over_len": 10, "at_genes": 500, "over_genes": 501},
            {"over_len", "over_genes"},
        ),
    ],
)
def test_length_or_gene_count_filter_is_strict(regions, counts, expected) -> None:
    selection = select_analysis_sequences(
        regions, Counter(counts), min_genes=500, target_coverage=0.9, max_sequences=200
    )
    assert selection.keep == expected
    assert selection.mode == "length_or_gene_threshold"


def test_organelles_stay_excluded_even_when_long() -> None:
    regions = {
        "chr1": _region("chr1", primary=True, length=20_000_000),
        "mt": _region("mt", primary=False, organelle=True, length=20_000_000),
    }
    selection = select_analysis_sequences(
        regions, Counter({"chr1": 10, "mt": 10}),
        min_genes=500, target_coverage=0.9, max_sequences=200,
    )
    assert selection.keep == {"chr1"}
    assert selection.total_genes == 10


def test_target_coverage_governs_ready() -> None:
    """``target_coverage`` is the retention bar for wgdi_ready=yes."""

    regions = {
        "chr1": _region("chr1", primary=True, length=20_000_000),
        "scaffold": _region("scaffold", primary=False),
    }
    counts = Counter({"chr1": 80, "scaffold": 20})

    strict = select_analysis_sequences(
        regions, counts, min_genes=500, target_coverage=0.9, max_sequences=200
    )
    assert strict.ratio == 0.8
    assert strict.ready == "marginal"

    relaxed = select_analysis_sequences(
        regions, counts, min_genes=500, target_coverage=0.75, max_sequences=200
    )
    assert relaxed.ready == "yes"

    hopeless = select_analysis_sequences(
        regions, Counter({"chr1": 40, "scaffold": 60}),
        min_genes=500, target_coverage=0.9, max_sequences=200,
    )
    assert hopeless.ratio == 0.4
    assert hopeless.ready == "no"


def test_out_of_range_target_coverage_is_rejected() -> None:
    regions = {"chr1": _region("chr1", primary=True, length=20_000_000)}
    for value in (0, -0.5, 1.5):
        try:
            select_analysis_sequences(
                regions, Counter({"chr1": 10}), min_genes=0,
                target_coverage=value, max_sequences=200,
            )
        except ValueError:
            continue
        raise AssertionError(f"target_coverage={value} should be rejected")


def test_eligible_sequences_reports_truncation() -> None:
    regions = {
        f"chr{index}": _region(f"chr{index}", primary=False, length=20_000_000)
        for index in range(1, 6)
    }
    counts = Counter({f"chr{index}": 100 + index for index in range(1, 6)})

    capped = select_analysis_sequences(
        regions, counts, min_genes=0, target_coverage=0.9, max_sequences=2
    )
    assert capped.eligible_sequences == 5
    assert len(capped.keep) == 2
    assert capped.truncated is True

    full = select_analysis_sequences(
        regions, counts, min_genes=0, target_coverage=0.9, max_sequences=200
    )
    assert full.eligible_sequences == 5
    assert full.truncated is False


def _seq(seqid: str, length: int, *, chrom: str = "", genome_type: str = "genomic") -> Region:
    return Region(
        seqid=seqid,
        length=length,
        genome_type=genome_type,
        chromosome=chrom,
        taxon_id="1",
        source_order=0,
        is_primary=bool(chrom),
    )


@pytest.mark.parametrize(
    ("exclude", "regions", "counts", "expected", "dropped"),
    [
        # 默认关闭：scaffold 照样进
        (
            False,
            {"CM1": _seq("CM1", 30_000_000, chrom="1"), "scaffold_17": _seq("scaffold_17", 12_000_000)},
            {"CM1": 900, "scaffold_17": 600},
            {"CM1", "scaffold_17"},
            0,
        ),
        # 有染色体标记时：未标记的（含命名不像 scaffold 的）都按 scaffold 剔除
        (
            True,
            {
                "CM075669.1": _seq("CM075669.1", 30_000_000, chrom="1"),
                "CM075670.1": _seq("CM075670.1", 28_000_000, chrom="2"),
                "scaffold_17": _seq("scaffold_17", 12_000_000),
                "NW_020000001.1": _seq("NW_020000001.1", 15_000_000),
            },
            {"CM075669.1": 900, "CM075670.1": 850, "scaffold_17": 600, "NW_020000001.1": 700},
            {"CM075669.1", "CM075670.1"},
            2,
        ),
        # 整份注释没有标记、名字又是数字：不能删光
        (
            True,
            {str(i): _seq(str(i), 40_000_000) for i in range(1, 6)},
            {str(i): 1200 for i in range(1, 6)},
            {"1", "2", "3", "4", "5"},
            0,
        ),
        # 纯 scaffold 级组装：过滤后为空，该物种不该进图
        (
            True,
            {f"scaffold_{i}": _seq(f"scaffold_{i}", 20_000_000) for i in range(1, 4)},
            {f"scaffold_{i}": 600 for i in range(1, 4)},
            set(),
            3,
        ),
    ],
)
def test_scaffold_filter(exclude, regions, counts, expected, dropped) -> None:
    selection = select_analysis_sequences(
        regions, Counter(counts), min_genes=500, target_coverage=0.9,
        max_sequences=200, exclude_scaffolds=exclude,
    )
    assert selection.keep == expected
    assert selection.excluded_scaffolds == dropped


def test_chromosome_marker_wins_over_scaffold_like_name() -> None:
    """名字里带 scaffold、但注释标了染色体，就按染色体保留。"""

    regions = {"scaffold_chr1": _seq("scaffold_chr1", 25_000_000, chrom="1")}
    selection = select_analysis_sequences(
        regions, Counter({"scaffold_chr1": 800}), min_genes=500,
        target_coverage=0.9, max_sequences=200, exclude_scaffolds=True,
    )
    assert selection.keep == {"scaffold_chr1"}
    assert selection.excluded_scaffolds == 0
