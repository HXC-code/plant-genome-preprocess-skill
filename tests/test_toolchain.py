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


@pytest.mark.parametrize("discovery", ["path", "override", "env"])
def test_tool_is_found_and_version_probed(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, discovery: str
) -> None:
    script = _make_fake_tool(tmp_path, "faketool", "7.8.9")
    monkeypatch.setenv("PATH", str(tmp_path) + os.pathsep + os.environ.get("PATH", ""))
    monkeypatch.delenv("PGCI_FAKETOOL", raising=False)

    if discovery == "override":
        located = toolchain.find_tool("faketool", override=str(script))
    elif discovery == "env":
        monkeypatch.setenv("MYTOOL", str(script))
        located = toolchain.find_tool("faketool", env_var="MYTOOL")
    else:
        located = toolchain.find_tool("faketool")

    assert located.available and located.kind == toolchain.NATIVE
    assert Path(located.path) == script.resolve()
    assert located.version == "7.8.9"


def test_missing_tool_is_unavailable_and_not_fatal(monkeypatch: pytest.MonkeyPatch) -> None:
    monkeypatch.setenv("PATH", "")
    monkeypatch.setattr(toolchain, "wsl_available", lambda: False)

    located = toolchain.find_tool("definitely-not-a-real-tool-xyz")

    assert not located.available and located.path == ""


def test_lookup_is_cached(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    _make_fake_tool(tmp_path, "faketool", "1.0")
    monkeypatch.setenv("PATH", str(tmp_path) + os.pathsep + os.environ.get("PATH", ""))

    assert toolchain.find_tool("faketool") is toolchain.find_tool("faketool")


def test_path_helpers_and_report(
    monkeypatch: pytest.MonkeyPatch, tmp_path: Path
) -> None:
    assert toolchain._looks_like_path(r"D:\data\genome.fa")
    assert toolchain._looks_like_path("/home/user/genome.fa")
    assert not toolchain._looks_like_path("-g")
    assert not toolchain._looks_like_path("genome.fa")

    monkeypatch.setattr(toolchain, "_run", lambda *a, **k: (127, ""))
    assert toolchain.wsl_path(r"D:\lab-task\01_data\x.fa") == "/mnt/d/lab-task/01_data/x.fa"

    _make_fake_tool(tmp_path, "faketool", "2.0")
    monkeypatch.setenv("PATH", str(tmp_path) + os.pathsep + os.environ.get("PATH", ""))
    monkeypatch.setattr(toolchain, "wsl_available", lambda: False)
    report = toolchain.toolchain_report(["faketool", "absent-tool-abc"])

    assert report["available"] == ["faketool"]
    assert report["missing"] == ["absent-tool-abc"]
