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
        # 没有 ##gff-version 的老式 9 列文件也要认出来
        (
            "chr1\tsrc\tgene\t1\t100\t.\t+\t.\tID=g1\n"
            "chr1\tsrc\tmRNA\t1\t100\t.\t+\t.\tID=t1;Parent=g1\n"
            "chr1\tsrc\tCDS\t1\t99\t.\t+\t0\tParent=t1\n",
            "gff3",
        ),
        (GTF_TEXT, "gtf"),
        (">chr1\nACGT\n", "fasta"),
        ("LOCUS       chr1    10 bp\n", "genbank"),
        (TABLE_TEXT, "annotation_table"),
        ("plain notes\nnothing structured\n", "text"),
    ],
)
def test_sniff_kind(tmp_path: Path, text: str, expected: str) -> None:
    assert misnamed.sniff_kind(_write(tmp_path / "sample.txt", text)) == expected


def test_scan_and_rename(tmp_path: Path) -> None:
    gff = _write(tmp_path / "nested" / "Genemodel_X.gff3.txt", GFF3_TEXT)
    table = _write(tmp_path / "X.annotations.txt", TABLE_TEXT)
    # 真正的元数据不能被当成数据
    _write(tmp_path / "_STATUS.txt", "已补全（2026-12-03）\n")
    _write(tmp_path / "README.md", "# notes\n\n- item\n")

    findings = misnamed.scan(tmp_path)

    assert {item.path for item in findings} == {gff, table}
    names = {item.path.name: item.suggested_name for item in findings}
    assert names["Genemodel_X.gff3.txt"] == "Genemodel_X.gff3"
    assert names["X.annotations.txt"] == "X.annotations.tsv"

    renamed = misnamed.apply(findings)

    assert {path.name for path in renamed} == {"Genemodel_X.gff3", "X.annotations.tsv"}
    assert not gff.exists()
    assert (tmp_path / "nested" / "Genemodel_X.gff3").read_text(encoding="utf-8") == GFF3_TEXT


def test_apply_refuses_to_overwrite(tmp_path: Path) -> None:
    _write(tmp_path / "g.gff3.txt", GFF3_TEXT)
    _write(tmp_path / "g.gff3", GFF3_TEXT)

    with pytest.raises(FileExistsError):
        misnamed.apply(misnamed.scan(tmp_path))


def test_scan_of_empty_directory(tmp_path: Path) -> None:
    assert misnamed.scan(tmp_path) == []
