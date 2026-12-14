"""Tests for standalone directory inspection and single-species preprocessing."""

from __future__ import annotations

import json
from pathlib import Path

from pgci_preprocess.quick_prepare import inspect_main, preprocess_species_main


def _write_raw_triplet(folder: Path) -> None:
    folder.mkdir(parents=True, exist_ok=True)
    (folder / "demo.gff3").write_text(
        "##gff-version 3\n"
        "chr1\tsrc\tregion\t1\t20000000\t.\t+\t.\tID=chr1;chromosome=1\n"
        "chr1\tsrc\tgene\t10\t18\t.\t+\t.\tID=g1\n"
        "chr1\tsrc\tmRNA\t10\t18\t.\t+\t.\tID=t1;Parent=g1\n"
        "chr1\tsrc\tCDS\t10\t18\t.\t+\t0\tParent=t1;protein_id=P1\n",
        encoding="utf-8",
    )
    (folder / "demo.cds.fa").write_text(">P1\nATGGCTTAA\n", encoding="utf-8")
    (folder / "demo.pep.fa").write_text(">P1\nMA\n", encoding="utf-8")


def _write_genome_and_gff(folder: Path) -> None:
    folder.mkdir(parents=True, exist_ok=True)
    # 30 bp chr1, CDS at 4..12 => ATGGCTTAA => MA*
    (folder / "sample.genome.fa").write_text(
        ">chr1\nAAAATGGCTTAAAAAAAAAAAAAAAAAAAA\n", encoding="utf-8"
    )
    (folder / "sample.gff3").write_text(
        "##gff-version 3\n"
        "chr1\tsrc\tregion\t1\t30\t.\t+\t.\tID=chr1;chromosome=1\n"
        "chr1\tsrc\tgene\t4\t12\t.\t+\t.\tID=g1\n"
        "chr1\tsrc\tmRNA\t4\t12\t.\t+\t.\tID=t1;Parent=g1\n"
        "chr1\tsrc\tCDS\t4\t12\t.\t+\t0\tParent=t1;protein_id=P1\n",
        encoding="utf-8",
    )


def _write_gtf_and_fasta(folder: Path) -> None:
    folder.mkdir(parents=True, exist_ok=True)
    (folder / "sample.gtf").write_text(
        'chr1\tsrc\tgene\t10\t18\t.\t+\t.\tgene_id "g1";\n'
        'chr1\tsrc\ttranscript\t10\t18\t.\t+\t.\tgene_id "g1"; transcript_id "t1";\n'
        'chr1\tsrc\texon\t10\t18\t.\t+\t.\tgene_id "g1"; transcript_id "t1";\n'
        'chr1\tsrc\tCDS\t10\t18\t.\t+\t0\tgene_id "g1"; transcript_id "t1"; protein_id "P1";\n',
        encoding="utf-8",
    )
    (folder / "sample.cds.fa").write_text(">P1\nATGGCTTAA\n", encoding="utf-8")
    (folder / "sample.pep.fa").write_text(">P1\nMA\n", encoding="utf-8")


def test_inspect_detects_ready_bundle_and_raw_directories(tmp_path: Path, capsys) -> None:
    raw = tmp_path / "raw_ath"
    _write_raw_triplet(raw)
    assert inspect_main(["--path", str(raw), "--json"]) == 0
    payload = json.loads(capsys.readouterr().out)
    assert payload["recommended_action"] == "needs_preprocess_complete_bundle"
    assert len(payload["raw_directories"]) == 1

    out_root = tmp_path / "processed"
    assert (
        preprocess_species_main(
            [
                "--species",
                "Arabidopsis thaliana",
                "--input-dir",
                str(raw),
                "--output-dir",
                str(out_root),
                "--json",
            ]
        )
        == 0
    )
    prep_payload = json.loads(capsys.readouterr().out)
    assert prep_payload["status"] == "OK"
    assert prep_payload["code"] == "Ath"

    # Inspect the generated bundle root directly
    assert inspect_main(["--path", str(out_root), "--json"]) == 0
    ready_payload = json.loads(capsys.readouterr().out)
    assert ready_payload["recommended_action"] == "ready_for_wgdi"
    assert ready_payload["ready_bundles"][0]["code"] == "Ath"

    # Also test human-readable output on raw genome+GFF folder
    raw_derive = tmp_path / "raw_derive"
    _write_genome_and_gff(raw_derive)
    assert inspect_main(["--path", str(raw_derive)]) == 0
    text_out = capsys.readouterr().out
    assert "needs_preprocess_derive_from_genome" in text_out


def test_preprocess_species_derives_from_genome_and_gtf(tmp_path: Path, capsys) -> None:
    raw_derive = tmp_path / "derive_sp"
    _write_genome_and_gff(raw_derive)
    out_derive = tmp_path / "out_derive"
    rc = preprocess_species_main(
        [
            "--species",
            "Oryza sativa",
            "--input-dir",
            str(raw_derive),
            "--output-dir",
            str(out_derive),
            "--min-genes-per-sequence",
            "0",
            "--min-length-bp-per-sequence",
            "0",
            "--json",
        ]
    )
    assert rc == 0
    derive_payload = json.loads(capsys.readouterr().out)
    assert derive_payload["status"] == "OK"
    assert derive_payload["code"] == "Osa"
    for suffix in (".pep", ".cds", ".new.gff", ".lens", ".qc.json"):
        assert (out_derive / "Osa" / f"Osa{suffix}").is_file()

    # GTF input mode
    raw_gtf = tmp_path / "gtf_sp"
    _write_gtf_and_fasta(raw_gtf)
    out_gtf = tmp_path / "out_gtf"
    rc_gtf = preprocess_species_main(
        [
            "--species",
            "Vitis vinifera",
            "--input-dir",
            str(raw_gtf),
            "--output-dir",
            str(out_gtf),
            "--min-genes-per-sequence",
            "0",
            "--min-length-bp-per-sequence",
            "0",
            "--json",
        ]
    )
    assert rc_gtf == 0
    gtf_payload = json.loads(capsys.readouterr().out)
    assert gtf_payload["status"] == "OK"
    assert gtf_payload["code"] == "Vvi"
    assert (out_gtf / "Vvi" / "Vvi.pep").is_file()
