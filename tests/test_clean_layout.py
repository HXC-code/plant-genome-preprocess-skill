from __future__ import annotations

from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]


def test_canonical_layout_has_no_duplicate_pipeline_layers() -> None:
    for legacy in ("preprocess", "pipeline", "extra_stages", "skill-packages"):
        assert not (ROOT / legacy).exists(), legacy

    for required in (
        "src/pgci_preprocess",
        "scripts/preprocess_complete_species.py",
        "scripts/run_wgd_parallel.py",
        "tests",
        "docs",
        "tools",
        "resources",
        "bin",
        "compat",
    ):
        assert (ROOT / required).exists(), required


def test_pyproject_and_skill_describe_the_flat_layout() -> None:
    pyproject = (ROOT / "pyproject.toml").read_text(encoding="utf-8")
    skill = (ROOT / "SKILL.md").read_text(encoding="utf-8")

    assert 'package-dir = {"" = "src"}' in pyproject
    assert 'testpaths = ["tests"]' in pyproject
    assert "src/" in skill
    assert "scripts/" in skill
    assert "compat/" in skill
