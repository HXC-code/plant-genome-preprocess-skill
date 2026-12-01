from __future__ import annotations

from collections import Counter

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


def test_gene_count_filter_applies_to_primary_chromosomes() -> None:
    regions = {
        "chr1": _region("chr1", primary=True),
        "scaffold": _region("scaffold", primary=False),
        "mt": _region("mt", primary=False, organelle=True),
    }
    selection = select_analysis_sequences(
        regions,
        Counter({"chr1": 100, "scaffold": 40, "mt": 20}),
        min_genes=50,
        target_coverage=0.9,
        max_sequences=200,
    )
    assert selection.keep == {"chr1"}
    assert selection.mode == "length_or_gene_threshold"
    assert selection.ratio == 0.7143
    # 71.4% retention is below the 90% target, so the bundle is usable but not
    # a full-fidelity view of the annotation.
    assert selection.ready == "marginal"


def test_gene_count_threshold_is_strict_and_has_no_coverage_fallback() -> None:
    regions = {
        "at_limit": _region("at_limit", primary=True),
        "above_limit": _region("above_limit", primary=True),
        "s1": _region("s1", primary=False),
        "s2": _region("s2", primary=False),
        "mt": _region("mt", primary=False, organelle=True),
    }
    selection = select_analysis_sequences(
        regions,
        Counter(
            {
                "at_limit": 100,
                "above_limit": 101,
                "s1": 99,
                "s2": 1000,
                "mt": 20,
            }
        ),
        min_genes=100,
        target_coverage=0.9,
        max_sequences=200,
    )
    assert selection.keep == {"above_limit", "s2"}
    assert selection.mode == "length_or_gene_threshold"
    assert selection.selected_genes == 1101
    assert selection.total_genes == 1300
    assert selection.ratio == 0.8469
    assert selection.ready == "marginal"


def test_long_sequences_pass_even_with_few_genes() -> None:
    regions = {
        "long_chr": _region("long_chr", primary=True, length=15_000_000),
        "short_dense": _region("short_dense", primary=False, length=5_000_000),
        "short_sparse": _region("short_sparse", primary=False, length=5_000_000),
        "mt": _region("mt", primary=False, organelle=True, length=400_000),
    }
    selection = select_analysis_sequences(
        regions,
        Counter({"long_chr": 60, "short_dense": 600, "short_sparse": 100, "mt": 20}),
        min_genes=500,
        target_coverage=0.9,
        max_sequences=200,
    )
    assert selection.keep == {"long_chr", "short_dense"}
    assert selection.mode == "length_or_gene_threshold"
    assert selection.selected_genes == 660
    assert selection.total_genes == 760
    assert selection.ready == "marginal"


def test_both_thresholds_are_strict() -> None:
    regions = {
        "at_length": _region("at_length", primary=False, length=10_000_000),
        "above_length": _region("above_length", primary=False, length=10_000_001),
        "at_genes": _region("at_genes", primary=False),
        "above_genes": _region("above_genes", primary=False),
    }
    selection = select_analysis_sequences(
        regions,
        Counter({"at_length": 10, "above_length": 10, "at_genes": 500, "above_genes": 501}),
        min_genes=500,
        target_coverage=0.9,
        max_sequences=200,
    )
    assert selection.keep == {"above_length", "above_genes"}


def test_organelles_stay_excluded_even_when_long() -> None:
    regions = {
        "chr1": _region("chr1", primary=True, length=20_000_000),
        "mt": _region("mt", primary=False, organelle=True, length=20_000_000),
    }
    selection = select_analysis_sequences(
        regions,
        Counter({"chr1": 10, "mt": 10}),
        min_genes=500,
        target_coverage=0.9,
        max_sequences=200,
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

