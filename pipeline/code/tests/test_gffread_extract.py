from __future__ import annotations

import os
import sys
from collections import Counter
from pathlib import Path

import pytest

from pgci_preprocess import gffread_extract, toolchain

FAKE_GFFREAD = '''\
import sys
from pathlib import Path

args = sys.argv[1:]
genome = gff = cds_out = pep_out = None
index = 0
while index < len(args):
    token = args[index]
    if token == "-g":
        genome = Path(args[index + 1]); index += 2; continue
    if token == "-x":
        cds_out = Path(args[index + 1]); index += 2; continue
    if token == "-y":
        pep_out = Path(args[index + 1]); index += 2; continue
    gff = Path(token); index += 1

mode = Path(__file__).with_suffix(".mode").read_text().strip()
if mode == "empty":
    sys.exit(0)
# Emit per-transcript records the way gffread names them.
if mode == "good":
    cds = "ATGGCTTAA"
    pep = "MA"
else:
    cds = "ATGGCTTAAA"      # 10 bp: not a multiple of three
    pep = "MA?"
if cds_out:
    cds_out.write_text(f">t1\\n{cds}\\n>t2\\n{cds}\\n", encoding="utf-8")
if pep_out:
    pep_out.write_text(f">t1\\n{pep}\\n>t2\\n{pep}\\n", encoding="utf-8")
'''

GFF_TEXT = (
    "##gff-version 3\n"
    "chr1\tsrc\tregion\t1\t100\t.\t+\t.\tID=chr1;chromosome=1\n"
    "chr1\tsrc\tgene\t10\t18\t.\t+\t.\tID=g1\n"
    "chr1\tsrc\tmRNA\t10\t18\t.\t+\t.\tID=t1;Parent=g1\n"
    "chr1\tsrc\tCDS\t10\t18\t.\t+\t0\tParent=t1;protein_id=P1\n"
    "chr1\tsrc\tgene\t30\t38\t.\t+\t.\tID=g2\n"
    "chr1\tsrc\tmRNA\t30\t38\t.\t+\t.\tID=t2;Parent=g2\n"
    "chr1\tsrc\tCDS\t30\t38\t.\t+\t0\tParent=t2;protein_id=P2\n"
)


@pytest.fixture(autouse=True)
def _clear_cache():
    toolchain.clear_cache()
    yield
    toolchain.clear_cache()


def _install_fake(tmp_path: Path, mode: str, monkeypatch: pytest.MonkeyPatch) -> Path:
    """Place a fake gffread on PATH that writes fixed CDS/PEP output."""

    tools = tmp_path / "bin"
    tools.mkdir()
    runner = tools / "fake_gffread_impl.py"
    runner.write_text(FAKE_GFFREAD, encoding="utf-8")
    Path(runner).with_suffix(".mode").write_text(mode, encoding="utf-8")
    if os.name == "nt":
        launcher = tools / "gffread.bat"
        launcher.write_text(
            f'@"{sys.executable}" "{runner}" %*\r\n', encoding="ascii"
        )
    else:
        launcher = tools / "gffread"
        launcher.write_text(
            f'#!/bin/sh\nexec "{sys.executable}" "{runner}" "$@"\n', encoding="utf-8"
        )
        launcher.chmod(0o755)
    monkeypatch.setenv("PATH", str(tools) + os.pathsep + os.environ.get("PATH", ""))
    return launcher


def _inputs(tmp_path: Path) -> tuple[Path, Path]:
    genome = tmp_path / "genome.fa"
    genome.write_text(">chr1\n" + "A" * 9 + "ATGGCTTAA" + "A" * 28 + "\n", encoding="utf-8")
    gff = tmp_path / "ann.gff"
    gff.write_text(GFF_TEXT, encoding="utf-8")
    return genome, gff


def test_mapping_uses_protein_ids(tmp_path: Path) -> None:
    _, gff = _inputs(tmp_path)
    mapping = gffread_extract._mapping_from_annotation(gff)

    assert mapping["t1"] == "P1"
    assert mapping["t2"] == "P2"


def test_rename_maps_and_counts(tmp_path: Path) -> None:
    source = tmp_path / "in.fa"
    source.write_text(">t1 desc here\nACGT\n>t2\nACGT\n>unknown\nACGT\n", encoding="utf-8")
    destination = tmp_path / "out.fa"
    counts: Counter = Counter()

    written = gffread_extract._rename_fasta(
        source, destination, {"t1": "P1", "t2": "P2"}, counts
    )

    assert written == {"P1", "P2"}
    assert counts["mapped"] == 2
    assert counts["unmapped"] == 1
    text = destination.read_text(encoding="utf-8")
    assert ">P1" in text and ">P2" in text and "unknown" not in text


def test_orf_quality_detects_broken_frames(tmp_path: Path) -> None:
    cds = tmp_path / "cds.fa"
    pep = tmp_path / "pep.fa"
    cds.write_text(">a\nATGGCTTAA\n>b\nATGGCTTAAA\n", encoding="utf-8")
    pep.write_text(">a\nMA\n>b\nMA?\n", encoding="utf-8")

    checked, clean = gffread_extract._orf_quality(cds, pep)

    assert checked == 2
    assert clean == 1


def test_extract_maps_records_for_the_pipeline(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    _install_fake(tmp_path, "good", monkeypatch)
    genome, gff = _inputs(tmp_path)
    cds_out = tmp_path / "derived.cds.fa"
    pep_out = tmp_path / "derived.pep.fa"

    result = gffread_extract.extract_with_gffread(
        genome, gff, cds_out, pep_out, staging=tmp_path / "staging"
    )

    assert result.counts["cds_records"] == 2
    assert ">P1" in cds_out.read_text(encoding="utf-8")
    assert ">P2" in pep_out.read_text(encoding="utf-8")
    assert result.counts["orf_clean"] == result.counts["orf_checked"]


def test_broken_output_is_rejected_by_the_orf_gate(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    _install_fake(tmp_path, "broken", monkeypatch)
    genome, gff = _inputs(tmp_path)

    with pytest.raises(gffread_extract.GffreadError, match="clean ORF"):
        gffread_extract.extract_with_gffread(
            genome, gff, tmp_path / "c.fa", tmp_path / "p.fa", staging=tmp_path / "s"
        )


def test_empty_output_is_rejected(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    _install_fake(tmp_path, "empty", monkeypatch)
    genome, gff = _inputs(tmp_path)

    with pytest.raises(gffread_extract.GffreadError, match="no records"):
        gffread_extract.extract_with_gffread(
            genome, gff, tmp_path / "c.fa", tmp_path / "p.fa", staging=tmp_path / "s"
        )


def test_missing_tool_raises(monkeypatch: pytest.MonkeyPatch) -> None:
    monkeypatch.setenv("PATH", "")
    monkeypatch.setattr(toolchain, "wsl_available", lambda: False)

    with pytest.raises(gffread_extract.GffreadError, match="not available"):
        gffread_extract.extract_with_gffread("g.fa", "a.gff", "c.fa", "p.fa")


def test_existing_outputs_are_not_overwritten(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    _install_fake(tmp_path, "good", monkeypatch)
    genome, gff = _inputs(tmp_path)
    cds_out = tmp_path / "c.fa"
    cds_out.write_text(">keep\nACGT\n", encoding="utf-8")

    with pytest.raises(gffread_extract.GffreadError, match="refusing to overwrite"):
        gffread_extract.extract_with_gffread(
            genome, gff, cds_out, tmp_path / "p.fa", staging=tmp_path / "s"
        )
