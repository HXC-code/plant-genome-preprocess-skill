"""Contract tests for the standalone tandem/short-block filter tool."""

from __future__ import annotations

import importlib.util
import subprocess
import sys
from pathlib import Path

import pytest

_TOOLS = Path(__file__).resolve().parents[1] / "tools"
_SPEC = importlib.util.spec_from_file_location("filter_tandem", _TOOLS / "filter_tandem.py")
assert _SPEC and _SPEC.loader
filter_tandem = importlib.util.module_from_spec(_SPEC)
_SPEC.loader.exec_module(filter_tandem)


HEADER = "id,chr1,chr2,start1,end1,start2,end2,length,ks\n"


def _row(idx: int, chr1: str, chr2: str, start1: int, start2: int, length: int) -> str:
    return f"b{idx},{chr1},{chr2},{start1},{start1 + 10},{start2},{start2 + 10},{length},0.5\n"


def test_is_tandem_same_chromosome_within_tolerance() -> None:
    row = {"chr1": "1", "chr2": "1", "start1": "100", "end1": "110", "start2": "250", "end2": "260"}
    assert filter_tandem.is_tandem(row, 200)
    assert not filter_tandem.is_tandem(row, 100)


def test_is_tandem_keeps_cross_chromosome_and_dirty_rows() -> None:
    cross = {"chr1": "1", "chr2": "2", "start1": "1", "end1": "2", "start2": "1", "end2": "2"}
    assert not filter_tandem.is_tandem(cross, 200)
    assert not filter_tandem.is_tandem({"chr1": "1"}, 200)


def test_filter_rows_tandem_and_min_length(tmp_path: Path) -> None:
    source = tmp_path / "in.bi.csv"
    source.write_text(
        HEADER
        + _row(1, "1", "1", 100, 150, 30)   # tandem -> removed
        + _row(2, "1", "2", 100, 900, 30)   # cross-chromosome, long -> kept
        + _row(3, "1", "2", 100, 900, 6),   # cross-chromosome, short -> min-length removes
        encoding="utf-8",
    )
    fieldnames, kept, removed, short = filter_tandem.filter_rows(str(source), 200, 10)
    assert (removed, short) == (1, 1)
    assert [row["id"] for row in kept] == ["b2"]
    assert fieldnames[0] == "id"


def test_cli_stats_line_and_output(tmp_path: Path) -> None:
    source = tmp_path / "in.bi.csv"
    destination = tmp_path / "out.bi.tf.csv"
    source.write_text(
        HEADER + _row(1, "1", "1", 100, 150, 30) + _row(2, "1", "2", 100, 900, 30),
        encoding="utf-8",
    )
    done = subprocess.run(
        [sys.executable, str(_TOOLS / "filter_tandem.py"), str(source), str(destination),
         "--min-length", "10"],
        capture_output=True, text=True, check=True,
    )
    assert "tandem filter: total=2 tandem_removed=1 short_removed=0 kept=1" in done.stderr
    lines = destination.read_text(encoding="utf-8").splitlines()
    assert len(lines) == 2 and lines[1].startswith("b2,")


def test_missing_header_is_rejected(tmp_path: Path) -> None:
    source = tmp_path / "empty.bi.csv"
    source.write_text("", encoding="utf-8")
    with pytest.raises(SystemExit):
        filter_tandem.filter_rows(str(source), 200, 0)