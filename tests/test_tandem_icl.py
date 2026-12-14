"""区块层提前落点：``icl`` 过滤的判据、边界与幂等性。

这一层的意义是让 ``.ks`` 一出生就不含注定要丢的基因对。所以测试的重点不是
“能删多少”，而是“删的和 blockinfo 层删的是同一批”——口径一旦漂移，提前过滤
就变成另一种结果，而不是同一种结果算得更早。
"""
from __future__ import annotations

from pathlib import Path

import pytest

from pgci_preprocess import tandem

Row = tuple[str, int, str, int]
Block = tuple[str, str, str, list[Row]]


def _write_icl(path: Path, blocks: list[Block]) -> None:
    lines: list[str] = []
    for index, (chrom1, chrom2, strand, rows) in enumerate(blocks, start=1):
        lines.append(
            f"# Alignment {index}: score=100 pvalue=0.1 N={len(rows)} {chrom1}&{chrom2} {strand}"
        )
        for gene1, order1, gene2, order2 in rows:
            lines.append(f"{gene1} {order1} {gene2} {order2} 1")
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def _filter(tmp_path: Path, blocks: list[Block], tandem_length: int = 200):
    source = tmp_path / "x.icl"
    target = tmp_path / "x.icl.tf"
    _write_icl(source, blocks)
    total, removed, kept = tandem.filter_icl_blocks(str(source), str(target), tandem_length)
    return total, removed, kept, target.read_text(encoding="utf-8")


def test_cross_chromosome_block_is_kept(tmp_path: Path) -> None:
    total, removed, kept, text = _filter(
        tmp_path, [("chr1", "chr2", "plus", [("a", 10, "b", 10), ("c", 34, "d", 34)])]
    )
    assert (total, removed, kept) == (1, 0, 1)
    assert text.count("# Alignment") == 1


def test_same_chromosome_tandem_block_is_removed(tmp_path: Path) -> None:
    """同染色体且起止都在容差内：整块删，块内行一条不留。"""
    total, removed, kept, text = _filter(
        tmp_path,
        [
            ("chr1", "chr1", "plus", [("a", 1, "b", 1), ("c", 16, "d", 16)]),
            ("chr1", "chr2", "plus", [("e", 1, "f", 1)]),
        ],
    )
    assert (total, removed, kept) == (2, 1, 1)
    assert "c 16" not in text
    assert "e 1 f 1" in text


def test_bounds_use_first_and_last_row_not_min_max(tmp_path: Path) -> None:
    """照抄 WGDI ``array[0]`` / ``array[-1]`` 的口径。

    这个块一条染色体递减、一条递增。按首末行算，两个差值分别是 400 和 600，
    都超出容差，应当保留；换成 min/max 归一化会得到 0，把块误删。
    """
    total, removed, kept, _text = _filter(
        tmp_path,
        [("chr1", "chr1", "minus", [("a", 500, "b", 100), ("c", 100, "d", 700)])],
    )
    assert (total, removed, kept) == (1, 0, 1)


def test_tandem_length_boundary_is_inclusive(tmp_path: Path) -> None:
    """单对块：差恰好 200 删，201 留（``<=`` 边界）。"""
    total, removed, kept, text = _filter(
        tmp_path,
        [
            ("chr1", "chr1", "plus", [("a", 1, "b", 201)]),
            ("chr1", "chr1", "plus", [("c", 1, "d", 202)]),
        ],
    )
    assert (total, removed, kept) == (2, 1, 1)
    assert "a 1 b 201" not in text
    assert "c 1 d 202" in text


def test_unparsable_header_keeps_block(tmp_path: Path) -> None:
    """头部缺染色体时不能当成同染色体：宁可漏删，交给 blockinfo 复核。"""
    source = tmp_path / "bad.icl"
    source.write_text(
        "# Alignment 1: score=1 pvalue=0.1 N=2\n"
        "a 1 b 1 1\n"
        "c 5 d 5 1\n",
        encoding="utf-8",
    )
    target = tmp_path / "bad.icl.tf"
    total, removed, kept = tandem.filter_icl_blocks(str(source), str(target), 200)
    assert (total, removed, kept) == (1, 0, 1)
    assert target.read_text(encoding="utf-8").count("# Alignment") == 1


def test_icl_then_blockinfo_is_idempotent(tmp_path: Path) -> None:
    """提前删过的块，blockinfo 层复核必须一个都删不出来。"""
    blocks: list[Block] = [
        ("chr1", "chr1", "plus", [("a", 1, "b", 1), ("c", 9, "d", 9)]),
        ("chr1", "chr2", "plus", [("e", 10, "f", 20), ("g", 30, "h", 40)]),
    ]
    total, removed, kept, _text = _filter(tmp_path, blocks)
    assert (total, removed, kept) == (2, 1, 1)

    # 按 WGDI block_info 的列布局，用保留块拼一份 blockinfo，坐标同样取首末行。
    blockinfo = tmp_path / "x.bi.csv"
    blockinfo.write_text(
        "chr1,start1,end1,chr2,start2,end2,length\n"
        "chr1,10,30,chr2,20,40,2\n",
        encoding="utf-8",
    )
    fieldnames, kept_rows, tf_removed, short = tandem.filter_blockinfo(str(blockinfo), 200, 0)
    assert fieldnames[0] == "chr1"
    assert len(kept_rows) == 1
    assert tf_removed == 0
    assert short == 0


def test_cli_entry_runs(tmp_path: Path, capsys: pytest.CaptureFixture[str]) -> None:
    source = tmp_path / "x.icl"
    _write_icl(source, [("chr1", "chr1", "plus", [("a", 1, "b", 1)])])
    target = tmp_path / "x.icl.tf"
    assert tandem.filter_icl_main([str(source), str(target), "--tandem-length", "200"]) == 0
    assert "icl filter: total=1 tandem_removed=1 kept=0" in capsys.readouterr().err


def test_empty_icl_yields_empty_output(tmp_path: Path) -> None:
    source = tmp_path / "empty.icl"
    source.write_text("", encoding="utf-8")
    target = tmp_path / "empty.icl.tf"
    assert tandem.filter_icl_blocks(str(source), str(target), 200) == (0, 0, 0)
    assert target.read_text(encoding="utf-8") == ""
