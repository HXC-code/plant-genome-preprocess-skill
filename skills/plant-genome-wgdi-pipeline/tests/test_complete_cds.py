"""require_complete_cds must reject 5'-partial and 3'-truncated models."""

from __future__ import annotations

import json
from pathlib import Path

import pytest

from pgci_preprocess.pipeline import PipelineOptions, SpeciesInput, process_species


def _make_species(tmp_path: Path) -> tuple[SpeciesInput, Path]:
    raw = tmp_path / "raw"
    raw.mkdir()
    # chr1 is 20 Mb so the sequence filter never interferes with this test.
    (raw / "anno.gff").write_text(
        "##gff-version 3\n"
        "chr1\tsrc\tregion\t1\t20000000\t.\t+\t.\tID=chr1;chromosome=1\n"
        # complete: ATG ... TAA
        "chr1\tsrc\tgene\t10\t18\t.\t+\t.\tID=g1\n"
        "chr1\tsrc\tmRNA\t10\t18\t.\t+\t.\tID=t1;Parent=g1\n"
        "chr1\tsrc\tCDS\t10\t18\t.\t+\t0\tParent=t1;protein_id=P1\n"
        # 5'-partial: no ATG
        "chr1\tsrc\tgene\t30\t38\t.\t+\t.\tID=g2\n"
        "chr1\tsrc\tmRNA\t30\t38\t.\t+\t.\tID=t2;Parent=g2\n"
        "chr1\tsrc\tCDS\t30\t38\t.\t+\t0\tParent=t2;protein_id=P2\n"
        # 3'-truncated: no stop codon
        "chr1\tsrc\tgene\t50\t55\t.\t+\t.\tID=g3\n"
        "chr1\tsrc\tmRNA\t50\t55\t.\t+\t.\tID=t3;Parent=g3\n"
        "chr1\tsrc\tCDS\t50\t55\t.\t+\t0\tParent=t3;protein_id=P3\n",
        encoding="utf-8",
    )
    (raw / "anno.cds.fa").write_text(
        ">P1\nATGGCTTAA\n>P2\nGCTTAA\n>P3\nATGGCT\n", encoding="utf-8"
    )
    (raw / "anno.pep.fa").write_text(">P1\nMA\n>P2\nA\n>P3\nMA\n", encoding="utf-8")
    species = SpeciesInput(
        show_id="1",
        code="Tst",
        species="Testus",
        order="",
        family="",
        directory=raw,
        gff_name="anno.gff",
        cds_name="anno.cds.fa",
        pep_name="anno.pep.fa",
        genome_name="",
        accession="",
    )
    return species, raw


def _run(tmp_path: Path, *, require_complete: bool) -> dict[str, object]:
    species, _ = _make_species(tmp_path)
    options = PipelineOptions(
        project_root=tmp_path,
        min_genes_per_sequence=0,
        min_length_bp_per_sequence=0,
        max_sequences=200,
        overwrite=True,
        require_complete_cds=require_complete,
    )
    return process_species(species, options)


@pytest.mark.parametrize(
    ("require_complete", "expected_genes", "rejections"),
    [
        (False, 3, {}),
        (True, 1, {"cds_missing_start_codon": 1, "cds_missing_stop_codon": 1}),
    ],
)
def test_require_complete_cds(
    tmp_path: Path, require_complete: bool, expected_genes: int, rejections: dict
) -> None:
    result = _run(tmp_path, require_complete=require_complete)

    assert result["status"] == "OK"
    assert result["n_representative_genes"] == expected_genes
    for reason, count in rejections.items():
        assert result["rejection_counts"].get(reason) == count


def test_option_is_recorded_in_the_qc_json(tmp_path: Path) -> None:
    species, _ = _make_species(tmp_path)
    options = PipelineOptions(
        project_root=tmp_path,
        write_reports=True,
        min_genes_per_sequence=0,
        min_length_bp_per_sequence=0,
        overwrite=True,
        require_complete_cds=True,
    )
    process_species(species, options)

    qc_path = tmp_path / "analysis_v2" / "Tst" / "Tst.qc.json"
    assert qc_path.is_file()
    qc = json.loads(qc_path.read_text(encoding="utf-8"))
    assert qc["sequence_selection"]["require_complete_cds"] is True
