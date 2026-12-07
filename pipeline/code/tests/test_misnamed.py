from __future__ import annotations

from pathlib import Path

import pytest

from pgci_preprocess import misnamed

GFF3_TEXT = (
    "##gff-version 3\n"
    "chr1\tsrc\tgene\t1\t100\t.\t+\t.\tID=g1\n"
    "chr1\tsrc\tmRNA\t1\t100\t.\t+\t.\tID=t1;Parent=g1\n"
    "chr1\tsrc\tCDS\t1\t99\t.\t+\t0\tParent=t1\n"
)

GTF_TEXT = (
    'chr1\tsrc\ttranscript\t1\t100\t.\t+\t.\tgene_id "g1"; transcript_id "t1";\n'
    'chr1\tsrc\texon\t1\t100\t.\t+\t.\tgene_id "g1"; transcript_id "t1";\n'
    'chr1\tsrc\tCDS\t1\t99\t.\t+\t0\tgene_id "g1"; transcript_id "t1";\n'
)

TABLE_TEXT = "".join(
    "\t".join(f"c{column}_{row}" for column in range(26)) + "\n" for row in range(4)
)


def _write(path: Path, text: str) -> Path:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(text, encoding="utf-8")
    return path


@pytest.mark.parametrize(
    ("text", "expected"),
    [
        (GFF3_TEXT, "gff3"),
        (GTF_TEXT, "gtf"),
        (">chr1\nACGT\n", "fasta"),
        ("LOCUS       chr1    10 bp\n", "genbank"),
        (TABLE_TEXT, "annotation_table"),
        ("plain notes\nnothing structured\n", "text"),
    ],
)
def test_sniff_kind(tmp_path: Path, text: str, expected: str) -> None:
    sample = _write(tmp_path / "sample.txt", text)
    assert misnamed.sniff_kind(sample) == expected


def test_gff3_without_pragma_is_detected(tmp_path: Path) -> None:
    text = (
        "chr1\tsrc\tgene\t1\t100\t.\t+\t.\tID=g1\n"
        "chr1\tsrc\tmRNA\t1\t100\t.\t+\t.\tID=t1;Parent=g1\n"
        "chr1\tsrc\tCDS\t1\t99\t.\t+\t0\tParent=t1\n"
    )
    sample = _write(tmp_path / "legacy.txt", text)
    assert misnamed.sniff_kind(sample) == "gff3"


def test_suggested_name_strips_appended_txt(tmp_path: Path) -> None:
    gff = _write(tmp_path / "Genemodel_X.gff3.txt", GFF3_TEXT)
    finding = misnamed.scan(tmp_path)
    assert [item.path for item in finding] == [gff]
    assert finding[0].suggested_name == "Genemodel_X.gff3"

    table = _write(tmp_path / "X.annotations.txt", TABLE_TEXT)
    finding = misnamed.scan(tmp_path)
    names = {item.path.name: item.suggested_name for item in finding}
    assert names["X.annotations.txt"] == "X.annotations.tsv"
    assert table.exists()


def test_scan_ignores_real_metadata(tmp_path: Path) -> None:
    _write(tmp_path / "_STATUS.txt", "已补全（2026-12-03）\n")
    _write(tmp_path / "README.md", "# notes\n\n- item\n")
    _write(tmp_path / "md5sum.txt", "abc123  genome.fa\n")
    assert misnamed.scan(tmp_path) == []


def test_scan_finds_nested_files(tmp_path: Path) -> None:
    nested = _write(tmp_path / "species" / "associated_files" / "g.gff3.txt", GFF3_TEXT)
    findings = misnamed.scan(tmp_path)
    assert [item.path for item in findings] == [nested]


def test_apply_renames_and_keeps_content(tmp_path: Path) -> None:
    source = _write(tmp_path / "g.gff3.txt", GFF3_TEXT)

    renamed = misnamed.apply(misnamed.scan(tmp_path))

    assert len(renamed) == 1
    assert not source.exists()
    assert renamed[0].name == "g.gff3"
    assert renamed[0].read_text(encoding="utf-8") == GFF3_TEXT


def test_apply_refuses_to_overwrite(tmp_path: Path) -> None:
    _write(tmp_path / "g.gff3.txt", GFF3_TEXT)
    _write(tmp_path / "g.gff3", GFF3_TEXT)

    with pytest.raises(FileExistsError):
        misnamed.apply(misnamed.scan(tmp_path))


def test_scan_of_empty_directory(tmp_path: Path) -> None:
    assert misnamed.scan(tmp_path) == []
