from __future__ import annotations

from pathlib import Path

from pgci_preprocess.wgdi_integrity import PNG_MAGIC, check_comparison_outputs


def _valid_folder(tmp_path: Path, prefix: str = "A") -> Path:
    folder = tmp_path / "cmp"
    folder.mkdir()
    for name in (".png", ".bk.png", ".kp.png", ".pf.png"):
        (folder / f"{prefix}{name}").write_bytes(PNG_MAGIC + b"\x00\x00IEND")
    (folder / f"{prefix}.ks").write_text(
        "id1\tid2\tka_NG86\tks_NG86\tka_YN00\tks_YN00\n"
        "A1g0001\tA2g0001\t0.01\t0.1\t0.01\t0.1\n",
        encoding="utf-8",
    )
    (folder / f"{prefix}.icl.raw").write_text(
        "# Alignment 1: score=1 pvalue=0.0 N=2 1&2 plus\nA1g0001 1 A2g0001 1 1\n",
        encoding="utf-8",
    )
    (folder / f"{prefix}.icl.tf").write_text(
        "# Alignment 1: score=1 pvalue=0.0 N=2 1&2 plus\nA1g0001 1 A2g0001 1 1\n",
        encoding="utf-8",
    )
    (folder / f"{prefix}.bi.csv").write_text(
        "id,chr1,chr2,start1,end1\n1,1,2,1,2\n", encoding="utf-8"
    )
    # header-only is legitimate (tandem removal can yield zero blocks)
    (folder / f"{prefix}.bi.c.csv").write_text("id,chr1,chr2\n", encoding="utf-8")
    return folder


def test_valid_outputs_pass(tmp_path: Path) -> None:
    folder = _valid_folder(tmp_path)
    assert check_comparison_outputs(folder, "A") == []


def test_truncated_png_fails(tmp_path: Path) -> None:
    folder = _valid_folder(tmp_path)
    (folder / "A.png").write_bytes(b"\x89PN")
    problems = check_comparison_outputs(folder, "A")
    assert "bad_png_magic:A.png" in problems


def test_garbage_ks_fails(tmp_path: Path) -> None:
    folder = _valid_folder(tmp_path)
    (folder / "A.ks").write_text("<html>error</html>\n", encoding="utf-8")
    assert "bad_ks_header:A.ks" in check_comparison_outputs(folder, "A")


def test_comment_only_icl_passes(tmp_path: Path) -> None:
    folder = _valid_folder(tmp_path)
    (folder / "A.icl.raw").write_text("# no alignments\n", encoding="utf-8")
    assert check_comparison_outputs(folder, "A") == []


def test_missing_file_reported(tmp_path: Path) -> None:
    folder = _valid_folder(tmp_path)
    (folder / "A.ks").unlink()
    assert "missing_or_empty:A.ks" in check_comparison_outputs(folder, "A")


def test_filtered_icl_required_by_default(tmp_path: Path) -> None:
    """交付目录里清洗后的共线性也必须在——Ks 就是吃它算出来的。"""
    folder = _valid_folder(tmp_path)
    (folder / "A.icl.tf").unlink()
    assert "missing_or_empty:A.icl.tf" in check_comparison_outputs(folder, "A")


def test_keep_tandem_folder_passes_without_filtered_icl(tmp_path: Path) -> None:
    """--keep-tandem 的结果没有 .icl.tf，显式关掉这一项后应判合格。"""
    folder = _valid_folder(tmp_path)
    (folder / "A.icl.tf").unlink()
    assert check_comparison_outputs(folder, "A", filtered_icl=False) == []