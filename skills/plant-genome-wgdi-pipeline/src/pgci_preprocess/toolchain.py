"""Locate optional external tools on this machine, including inside WSL.

Species preprocessing is deliberately not dependent on these tools: every one of
them has a pure-Python fallback.  This module exists so a run can *report* what
is available and pick the best available backend instead of failing.

Discovery order for a tool name:

1. explicit override argument (CLI flag);
2. ``PGCI_<NAME>`` / the tool's conventional env var (e.g. ``GFFREAD``);
3. ``PATH`` of the current interpreter;
4. conda environment ``bin``/``Scripts`` directories;
5. a WSL login shell (``wsl -e bash -lc 'command -v NAME'``), because this lab
   installs HTS tools inside micromamba environments under WSL.
"""

from __future__ import annotations

import json
import os
import shutil
import subprocess
from dataclasses import dataclass, field
from pathlib import Path

NATIVE = "native"
WSL = "wsl"

DEFAULT_TIMEOUT = 60


@dataclass(frozen=True, slots=True)
class ToolLocation:
    """Where a tool was found and how to invoke it."""

    name: str
    kind: str
    path: str
    version: str = ""
    distro: str = ""
    #: Extra environment assignments needed for the invocation to work.
    env: dict[str, str] = field(default_factory=dict)

    @property
    def available(self) -> bool:
        return bool(self.path)

    @property
    def is_wsl(self) -> bool:
        return self.kind == WSL

    def describe(self) -> str:
        version = f" {self.version}" if self.version else ""
        if self.is_wsl:
            distro = self.distro or "default distro"
            return f"{self.name}{version} (WSL:{distro}) {self.path}"
        return f"{self.name}{version} {self.path}"

    def as_dict(self) -> dict[str, object]:
        return {
            "name": self.name,
            "kind": self.kind,
            "path": self.path,
            "version": self.version,
            "distro": self.distro,
            "available": self.available,
        }


_CACHE: dict[tuple[str, str], ToolLocation] = {}
_WSL_AVAILABLE: bool | None = None


def _run(command: list[str], *, timeout: int = DEFAULT_TIMEOUT) -> tuple[int, str]:
    try:
        completed = subprocess.run(
            command,
            capture_output=True,
            text=True,
            timeout=timeout,
            check=False,
        )
    except (OSError, subprocess.SubprocessError):
        return 127, ""
    return completed.returncode, (completed.stdout or "") + (completed.stderr or "")


def wsl_available() -> bool:
    """True when a WSL interpreter can be started from this process."""

    global _WSL_AVAILABLE
    if _WSL_AVAILABLE is None:
        if os.name != "nt":
            _WSL_AVAILABLE = False
        else:
            code, _ = _run(["wsl", "-e", "bash", "-lc", "true"], timeout=30)
            _WSL_AVAILABLE = code == 0
    return _WSL_AVAILABLE


def wsl_path(windows_path: str | Path, *, distro: str = "") -> str:
    """Translate a Windows path to its WSL mount path (``/mnt/d/...``)."""

    text = str(Path(windows_path))
    command = ["wsl"]
    if distro:
        command += ["-d", distro]
    command += ["--", "wslpath", "-a", "-u", text]
    code, output = _run(command, timeout=30)
    converted = output.strip().splitlines()
    if code != 0 or not converted:
        # Fall back to the deterministic C:/D: mapping when wslpath is missing.
        drive = text[:1].casefold()
        remainder = text[2:].replace("\\", "/") if len(text) > 2 else ""
        if len(text) > 1 and text[1] == ":":
            return f"/mnt/{drive}{remainder}"
        return text.replace("\\", "/")
    return converted[0].strip()


def _conda_bin_directories() -> list[Path]:
    """Environment directories for a conda installation, if any."""

    directories: list[Path] = []
    prefixes: list[Path] = []
    configured = os.environ.get("CONDA_PREFIX", "").strip()
    if configured:
        prefixes.append(Path(configured))
    roots = [
        os.environ.get("CONDA_ROOT", ""),
        os.environ.get("CONDA_EXE", ""),
    ]
    for value in roots:
        if not value.strip():
            continue
        path = Path(value)
        prefixes.append(path.parent.parent if path.name.lower().startswith("conda") else path)
    for prefix in prefixes:
        if not prefix.is_dir():
            continue
        envs = prefix / "envs"
        if envs.is_dir():
            directories.extend(sorted(child for child in envs.iterdir() if child.is_dir()))
        directories.append(prefix)
    # De-duplicate while keeping order.
    seen: set[str] = set()
    unique: list[Path] = []
    for directory in directories:
        key = str(directory).casefold()
        if key in seen:
            continue
        seen.add(key)
        unique.append(directory)
    return unique


def _native_executable_directories() -> list[Path]:
    directories: list[Path] = []
    for entry in os.environ.get("PATH", "").split(os.pathsep):
        if entry.strip():
            directories.append(Path(entry.strip()))
    for prefix in _conda_bin_directories():
        directories.append(prefix / "Scripts" if os.name == "nt" else prefix / "bin")
        directories.append(prefix / "bin")
        directories.append(prefix)
    return directories


def _find_native(name: str) -> str:
    resolved = shutil.which(name)
    if resolved:
        return resolved
    suffixes = [""] if os.name != "nt" else [".exe", ".cmd", ".bat", ""]
    for directory in _native_executable_directories():
        for suffix in suffixes:
            candidate = directory / f"{name}{suffix}"
            if candidate.is_file():
                return str(candidate)
    return ""


def _probe_version(command: list[str]) -> str:
    code, output = _run(command, timeout=30)
    if code != 0:
        return ""
    for line in output.splitlines():
        text = line.strip()
        if not text:
            continue
        # gffread prints the bare number; many tools print "name vX.Y".
        for token in text.split():
            stripped = token.lstrip("vV")
            if stripped and stripped[0].isdigit():
                return stripped
        return text[:60]
    return ""


def find_tool(name: str, *, override: str = "", env_var: str = "") -> ToolLocation:
    """Locate ``name`` natively or inside WSL. Results are cached per process."""

    cache_key = (name, f"{override}|{env_var}")
    cached = _CACHE.get(cache_key)
    if cached is not None:
        return cached

    candidate = override.strip()
    if not candidate and env_var:
        candidate = os.environ.get(env_var, "").strip()
    if not candidate:
        candidate = os.environ.get(f"PGCI_{name.upper()}", "").strip()

    if candidate:
        path = Path(candidate).expanduser()
        if path.is_file():
            located = ToolLocation(
                name=name,
                kind=NATIVE,
                path=str(path.resolve()),
                version=_probe_version([str(path.resolve()), "--version"]),
            )
            _CACHE[cache_key] = located
            return located
        resolved = shutil.which(candidate)
        if resolved:
            located = ToolLocation(
                name=name,
                kind=NATIVE,
                path=resolved,
                version=_probe_version([resolved, "--version"]),
            )
            _CACHE[cache_key] = located
            return located

    native = _find_native(name)
    if native:
        located = ToolLocation(
            name=name,
            kind=NATIVE,
            path=native,
            version=_probe_version([native, "--version"]),
        )
        _CACHE[cache_key] = located
        return located

    located = _find_in_wsl(name)
    _CACHE[cache_key] = located
    return located


def _find_in_wsl(name: str) -> ToolLocation:
    if not wsl_available():
        return ToolLocation(name=name, kind=WSL, path="")
    code, output = _run(
        ["wsl", "-e", "bash", "-lc", f"command -v {name} 2>/dev/null"],
        timeout=60,
    )
    lines = [line.strip() for line in output.splitlines() if line.strip()]
    path = lines[0] if code == 0 and lines else ""
    if not path:
        return ToolLocation(name=name, kind=WSL, path="")
    version = _probe_version(["wsl", "-e", "bash", "-lc", f"{path} --version"])
    distro = ""
    code, distro_output = _run(
        ["wsl", "-e", "bash", "-lc", "echo $WSL_DISTRO_NAME"], timeout=30
    )
    if code == 0 and distro_output.strip():
        distro = distro_output.strip().splitlines()[0]
    return ToolLocation(
        name=name,
        kind=WSL,
        path=path,
        version=version,
        distro=distro,
    )


def run_tool(
    tool: ToolLocation,
    arguments: list[str],
    *,
    timeout: int = 3600,
    cwd: str | Path | None = None,
) -> tuple[int, str]:
    """Invoke a located tool, translating paths when it lives inside WSL."""

    if not tool.available:
        raise FileNotFoundError(f"{tool.name} is not available")
    if tool.is_wsl:
        converted = [wsl_path(item, distro=tool.distro) if _looks_like_path(item) else item for item in arguments]
        command = ["wsl"]
        if tool.distro:
            command += ["-d", tool.distro]
        command += ["--", tool.path, *converted]
        if cwd is not None:
            command = ["wsl"]
            if tool.distro:
                command += ["-d", tool.distro]
            command += ["--", "bash", "-lc",
                        f"cd {wsl_path(cwd, distro=tool.distro)} && "
                        + " ".join([tool.path, *(f"'{item}'" for item in converted)])]
        return _run(command, timeout=timeout)
    command = [tool.path, *arguments]
    try:
        completed = subprocess.run(
            command,
            capture_output=True,
            text=True,
            timeout=timeout,
            check=False,
            cwd=str(cwd) if cwd is not None else None,
        )
    except (OSError, subprocess.SubprocessError) as exc:
        return 127, str(exc)
    return completed.returncode, (completed.stdout or "") + (completed.stderr or "")


def _looks_like_path(value: str) -> bool:
    if not value or value.startswith("-"):
        return False
    return (
        len(value) > 1
        and value[1] == ":"
        or value.startswith("\\\\")
        or value.startswith("/")
    )


def clear_cache() -> None:
    """Drop cached discovery results (used by tests and long-lived hosts)."""

    global _WSL_AVAILABLE
    _CACHE.clear()
    _WSL_AVAILABLE = None


def toolchain_report(names: list[str]) -> dict[str, object]:
    """Structured availability report suitable for doctor output."""

    entries = [find_tool(name).as_dict() for name in names]
    return {
        "wsl_available": wsl_available(),
        "tools": entries,
        "available": [entry["name"] for entry in entries if entry["available"]],
        "missing": [entry["name"] for entry in entries if not entry["available"]],
    }


def dump_report(names: list[str]) -> str:
    return json.dumps(toolchain_report(names), ensure_ascii=False, indent=2)
