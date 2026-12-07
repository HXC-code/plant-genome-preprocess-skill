from __future__ import annotations

import os
from pathlib import Path

import pytest

from pgci_preprocess import toolchain


@pytest.fixture(autouse=True)
def _clear_cache():
    toolchain.clear_cache()
    yield
    toolchain.clear_cache()


def _make_fake_tool(directory: Path, name: str, version: str = "9.9.9") -> Path:
    if os.name == "nt":
        script = directory / f"{name}.bat"
        script.write_text(f"@echo {version}\r\n", encoding="ascii")
    else:
        script = directory / name
        script.write_text(f"#!/bin/sh\necho {version}\n", encoding="utf-8")
        script.chmod(0o755)
    return script


def test_find_tool_uses_path_lookup(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    _make_fake_tool(tmp_path, "faketool", "1.2.3")
    monkeypatch.setenv("PATH", str(tmp_path) + os.pathsep + os.environ.get("PATH", ""))
    monkeypatch.delenv("PGCI_FAKETOOL", raising=False)

    located = toolchain.find_tool("faketool")

    assert located.available
    assert located.kind == toolchain.NATIVE
    assert located.version == "1.2.3"


def test_explicit_override_wins(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    explicit = _make_fake_tool(tmp_path, "faketool", "4.5.6")
    located = toolchain.find_tool("faketool", override=str(explicit))

    assert located.available
    assert Path(located.path) == explicit.resolve()


def test_env_var_override_is_honoured(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    explicit = _make_fake_tool(tmp_path, "faketool", "7.8.9")
    monkeypatch.setenv("MYTOOL", str(explicit))

    located = toolchain.find_tool("faketool", env_var="MYTOOL")

    assert located.available
    assert Path(located.path) == explicit.resolve()


def test_missing_tool_reports_unavailable(monkeypatch: pytest.MonkeyPatch) -> None:
    monkeypatch.setenv("PATH", "")
    monkeypatch.setattr(toolchain, "wsl_available", lambda: False)

    located = toolchain.find_tool("definitely-not-a-real-tool-xyz")

    assert not located.available
    assert located.path == ""


def test_results_are_cached(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    _make_fake_tool(tmp_path, "faketool", "1.0")
    monkeypatch.setenv("PATH", str(tmp_path) + os.pathsep + os.environ.get("PATH", ""))

    first = toolchain.find_tool("faketool")
    second = toolchain.find_tool("faketool")

    assert first is second


def test_looks_like_path() -> None:
    assert toolchain._looks_like_path(r"D:\data\genome.fa")
    assert toolchain._looks_like_path("/home/user/genome.fa")
    assert not toolchain._looks_like_path("-g")
    assert not toolchain._looks_like_path("genome.fa")
    assert not toolchain._looks_like_path("")


def test_wsl_path_falls_back_to_drive_mapping(monkeypatch: pytest.MonkeyPatch) -> None:
    monkeypatch.setattr(toolchain, "_run", lambda *a, **k: (127, ""))
    assert toolchain.wsl_path(r"D:\lab-task\01_data\x.fa") == "/mnt/d/lab-task/01_data/x.fa"


def test_report_lists_available_and_missing(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    _make_fake_tool(tmp_path, "faketool", "2.0")
    monkeypatch.setenv("PATH", str(tmp_path) + os.pathsep + os.environ.get("PATH", ""))
    monkeypatch.setattr(toolchain, "wsl_available", lambda: False)

    report = toolchain.toolchain_report(["faketool", "absent-tool-abc"])

    assert report["available"] == ["faketool"]
    assert report["missing"] == ["absent-tool-abc"]
    assert report["wsl_available"] is False
