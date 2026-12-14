"""Read-only environment and project preflight checks."""

from __future__ import annotations

import csv
import importlib.util
import os
import re
import shutil
import subprocess
import sys
from dataclasses import dataclass
from pathlib import Path

from pgci_preprocess.pipeline import discover_species
from pgci_preprocess.species_names import SpeciesNamingError, load_species_names
from pgci_preprocess.toolchain import find_tool, toolchain_report


@dataclass(frozen=True)
class DoctorCheck:
    name: str
    status: str
    detail: str

    def as_dict(self) -> dict[str, str]:
        return {"name": self.name, "status": self.status, "detail": self.detail}


def _resolve_executable(
    requested: str = "",
    *,
    env_name: str = "",
    legacy_env_name: str = "",
    candidates: tuple[Path, ...] = (),
) -> str:
    value = requested.strip()
    if not value and env_name:
        value = os.environ.get(env_name, "").strip()
    if not value and legacy_env_name:
        value = os.environ.get(legacy_env_name, "").strip()
    if value:
        path = Path(value).expanduser()
        if path.is_file():
            return str(path.resolve())
        if path.is_dir():
            for candidate_name in ("perl", "perl.exe"):
                sub = path / candidate_name
                if sub.is_file():
                    return str(sub.resolve())
        resolved = shutil.which(value)
        return resolved or ""
    for candidate in candidates:
        if candidate.is_file():
            return str(candidate.resolve())
    return ""


def _executable_check(
    checks: list[DoctorCheck],
    name: str,
    requested: str,
    env_name: str,
    candidates: tuple[Path, ...],
    *,
    legacy_env_name: str = "",
) -> str:
    resolved = _resolve_executable(
        requested,
        env_name=env_name,
        legacy_env_name=legacy_env_name,
        candidates=candidates,
    )
    if not resolved:
        resolved = shutil.which(name) or ""
    if resolved:
        checks.append(DoctorCheck(name, "PASS", resolved))
    else:
        hint = f"; set {env_name} or pass an explicit path" if env_name else ""
        checks.append(DoctorCheck(name, "FAIL", f"not found{hint}"))
    return resolved


def _find_pal2nal() -> Path | None:
    """Locate pal2nal.pl without importing wgdi at top level."""
    configured = os.environ.get("WGDI_PAL2NAL") or os.environ.get("PAL2NAL")
    if configured:
        path = Path(configured).expanduser()
        return path.resolve() if path.is_file() else None
    here = Path(__file__).resolve()
    candidates: list[Path] = []
    for index in (2, 3):
        if len(here.parents) > index:
            base = here.parents[index]
            candidates.append(base / "tools" / "pal2nal.v14" / "pal2nal.pl")
            candidates.append(base / "external" / "pal2nal.v14" / "pal2nal.pl")
    candidates.append(Path.cwd() / "tools" / "pal2nal.v14" / "pal2nal.pl")
    candidates.append(Path.cwd() / "code" / "tools" / "pal2nal.v14" / "pal2nal.pl")
    return next((path for path in candidates if path.is_file()), None)


def _wgdi_probe(
    check_name: str,
    executable: str,
    *,
    python_executable: str = "",
    bash_executable: str = "",
) -> DoctorCheck:
    """Run the actual launcher so import and startup failures fail doctor."""

    path = Path(executable)
    if path.suffix.casefold() == ".py":
        py_exec = python_executable or sys.executable
        command = [py_exec, executable, "--version"]
    elif path.is_file() and path.suffix.casefold() not in {".exe", ".cmd", ".bat"}:
        bash = bash_executable or shutil.which("bash") or ""
        if not bash:
            return DoctorCheck(
                check_name,
                "FAIL",
                "bash is required to run non-Python shell launcher",
            )
        command = [bash, executable, "--version"]
    else:
        command = [executable, "--version"]
    try:
        completed = subprocess.run(
            command,
            capture_output=True,
            text=True,
            timeout=30,
            check=False,
        )
    except (OSError, subprocess.SubprocessError) as exc:
        return DoctorCheck(check_name, "FAIL", str(exc))
    output = (completed.stdout or completed.stderr).strip().splitlines()
    detail = output[-1] if output else "no version output"
    if completed.returncode == 0:
        return DoctorCheck(check_name, "PASS", detail)
    return DoctorCheck(
        check_name,
        "FAIL",
        f"exit={completed.returncode}: {detail}",
    )


def _check_pandas_version(python_exe: Path | None, *, explicit_override: bool) -> DoctorCheck:
    """Verify pandas 2.x for wgdi==0.75 compatibility."""
    version_str = ""
    if python_exe is None or python_exe.resolve() == Path(sys.executable).resolve():
        try:
            import pandas as _pd
            version_str = str(getattr(_pd, "__version__", ""))
        except ImportError:
            version_str = ""
    else:
        try:
            done = subprocess.run(
                [str(python_exe), "-c", "import pandas; print(pandas.__version__)"],
                capture_output=True,
                text=True,
                timeout=30,
                check=False,
            )
            if done.returncode == 0:
                version_str = done.stdout.strip().splitlines()[-1] if done.stdout.strip() else ""
        except (OSError, subprocess.SubprocessError):
            version_str = ""
    if not version_str:
        status = "WARN" if explicit_override else "FAIL"
        return DoctorCheck(
            "pandas_2x",
            status,
            "pandas not found; install locked runtime via requirements-wgdi-validated.txt",
        )
    major_token = version_str.split(".", 1)[0]
    try:
        major = int(major_token)
    except ValueError:
        return DoctorCheck("pandas_2x", "WARN", f"unrecognized pandas version: {version_str}")
    if major >= 3:
        return DoctorCheck(
            "pandas_2x",
            "FAIL",
            f"pandas {version_str} breaks wgdi==0.75; install pandas 2.x via requirements-wgdi-validated.txt",
        )
    if major < 2:
        return DoctorCheck(
            "pandas_2x",
            "WARN",
            f"pandas {version_str} is older than validated 2.x; consider requirements-wgdi-validated.txt",
        )
    return DoctorCheck("pandas_2x", "PASS", f"pandas {version_str}")


def _check_muscle_version(muscle_executable: str) -> DoctorCheck:
    """Verify MUSCLE >= 5 (-align/-output CLI syntax required by wgdi_compat)."""
    try:
        done = subprocess.run(
            [muscle_executable, "-version"],
            capture_output=True,
            text=True,
            timeout=15,
            check=False,
        )
    except (OSError, subprocess.SubprocessError) as exc:
        return DoctorCheck("muscle_v5", "WARN", f"could not verify MUSCLE >= 5 ({exc})")
    combined = "\n".join(part for part in (done.stdout, done.stderr) if part).strip()
    lines = [line.strip() for line in combined.splitlines() if line.strip()]
    first_line = lines[0] if lines else ""
    match = re.search(r"\bmuscle\s+v?(\d+)\.", combined, re.IGNORECASE)
    if not match:
        return DoctorCheck(
            "muscle_v5",
            "WARN",
            f"could not verify MUSCLE >= 5 ({first_line or 'no version output'})",
        )
    major = int(match.group(1))
    if major < 5:
        return DoctorCheck(
            "muscle_v5",
            "FAIL",
            f"MUSCLE v{major} detected ({first_line}); wgdi_compat requires MUSCLE v5 (-align/-output). "
            "Install muscle>=5, e.g. conda install -c bioconda 'muscle>=5'",
        )
    return DoctorCheck("muscle_v5", "PASS", first_line)


def _biopython_interpreters() -> list[str]:
    """Interpreters on this machine that can import Biopython (best effort)."""

    candidates: list[Path] = [Path(sys.executable)]
    for name in ("python", "python3", "py"):
        resolved = shutil.which(name)
        if resolved:
            candidates.append(Path(resolved))
    extra = os.environ.get("PGCI_PYTHON_CANDIDATES", "")
    candidates.extend(Path(item) for item in extra.split(os.pathsep) if item.strip())
    found: list[str] = []
    seen: set[str] = set()
    for candidate in candidates:
        if not candidate.is_file():
            continue
        resolved = str(candidate.resolve())
        if resolved in seen:
            continue
        seen.add(resolved)
        try:
            completed = subprocess.run(
                [resolved, "-c", "import Bio, sys; print(Bio.__version__)"],
                capture_output=True,
                text=True,
                timeout=20,
                check=False,
            )
        except (OSError, subprocess.SubprocessError):
            continue
        version = completed.stdout.strip()
        if completed.returncode == 0 and version:
            found.append(f"{resolved} (Bio {version})")
    return found


def run_doctor(
    project_root: Path | str,
    *,
    workflow: str = "preprocess",
    require_gbff: bool = False,
    allow_empty: bool = False,
    env_only: bool = False,
    executables: dict[str, str] | None = None,
) -> dict[str, object]:
    """Inspect a project without creating, installing or modifying anything."""

    if workflow not in {"preprocess", "diamond", "blast", "wgdi", "full"}:
        raise ValueError("workflow must be preprocess, diamond, blast, wgdi or full")
    root = Path(project_root).expanduser().resolve()
    overrides = executables or {}
    checks: list[DoctorCheck] = []
    python_ok = sys.version_info >= (3, 11)
    checks.append(
        DoctorCheck(
            "python>=3.11",
            "PASS" if python_ok else "FAIL",
            f"{sys.version.split()[0]} ({sys.executable})",
        )
    )
    # Optional accelerator for genome+GFF derivation.  Preprocessing never
    # depends on it, so absence is a WARN that names the fallback instead of a
    # failure that would block another machine.
    gffread = find_tool("gffread")
    if gffread.available:
        checks.append(
            DoctorCheck(
                "gffread",
                "PASS",
                gffread.describe() + " (optional genome+GFF backend)",
            )
        )
    else:
        checks.append(
            DoctorCheck(
                "gffread",
                "WARN",
                "not found natively or in WSL; genome+GFF derivation uses the "
                "built-in extractor. Install gffread only if you want the "
                "alternative backend or GTF/BED conversion.",
            )
        )
    biopython = importlib.util.find_spec("Bio")
    if biopython:
        checks.append(DoctorCheck("biopython", "PASS", "available"))
    else:
        interpreters = _biopython_interpreters()
        detail = "required only for GBFF conversion" if not require_gbff else "required for GBFF conversion"
        if interpreters:
            detail += "; interpreters with Biopython available: " + ", ".join(interpreters)
            detail += " (run GBFF conversion with one of these, or install biopython>=1.83 here)"
        else:
            detail += "; install biopython>=1.83 (e.g. pip install 'biopython>=1.83')"
        checks.append(
            DoctorCheck(
                "biopython",
                "FAIL" if require_gbff else "WARN",
                detail,
            )
        )

    species_count = 0
    inventory_path = root / "resources" / "download_inventory.tsv"
    downloads = root / "data" / "downloads"
    if env_only:
        checks.append(DoctorCheck("project_root", "PASS", "skipped (--env-only)"))
    elif not root.is_dir():
        checks.append(DoctorCheck("project_root", "FAIL", str(root)))
    else:
        checks.append(DoctorCheck("project_root", "PASS", str(root)))
        checks.append(
            DoctorCheck(
                "downloads_directory",
                "PASS" if downloads.is_dir() else "FAIL",
                str(downloads),
            )
        )
        if not inventory_path.is_file():
            checks.append(DoctorCheck("inventory", "FAIL", f"missing: {inventory_path}"))
        else:
            try:
                with inventory_path.open(encoding="utf-8-sig", newline="") as handle:
                    reader = csv.DictReader(handle, delimiter="\t")
                    fields = reader.fieldnames or []
                    rows = list(reader)
                required = {"showid", "Order", "Family", "Species", "gff", "genome", "cds", "pep"}
                missing_columns = sorted(required - set(fields))
                if missing_columns:
                    checks.append(DoctorCheck("inventory_header", "FAIL", ", ".join(missing_columns)))
                else:
                    checks.append(DoctorCheck("inventory_header", "PASS", str(inventory_path)))
                ids = [str(row.get("showid", "")).strip() for row in rows if str(row.get("showid", "")).strip()]
                names = load_species_names(root)
                if names is None:
                    checks.append(
                        DoctorCheck(
                            "species_abbreviations",
                            "WARN",
                            "resources/species_abbreviations.tsv not found; "
                            "artifact names would fall back to legacy s<show_id> codes. "
                            "Copy the table shipped with the package or run init-project.",
                        )
                    )
                else:
                    missing_codes = [show_id for show_id in ids if show_id not in names.by_show_id]
                    checks.append(
                        DoctorCheck(
                            "species_abbreviations",
                            "FAIL" if missing_codes else "PASS",
                            (
                                "missing show_id: " + ",".join(missing_codes[:10])
                                if missing_codes
                                else f"{len(ids)} inventory IDs mapped from {names.path}"
                            ),
                        )
                    )
                if len(ids) != len(set(ids)):
                    checks.append(DoctorCheck("inventory_unique_ids", "FAIL", "duplicate showid values"))
                else:
                    checks.append(DoctorCheck("inventory_unique_ids", "PASS", str(len(ids))))
                species = discover_species(root)
                species_count = len(species)
                if len(species) != len(ids):
                    checks.append(
                        DoctorCheck(
                            "inventory_species_directories",
                            "FAIL",
                            f"inventory IDs={len(ids)}, discovered species={len(species)}",
                        )
                    )
                else:
                    checks.append(DoctorCheck("inventory_species_directories", "PASS", str(len(species))))
                if not species:
                    checks.append(
                        DoctorCheck(
                            "species_count",
                            "WARN" if allow_empty else "FAIL",
                            "0 registered species",
                        )
                    )
                else:
                    checks.append(DoctorCheck("species_count", "PASS", str(len(species))))
                missing_files: list[str] = []
                escaping_files: list[str] = []
                for item in species:
                    for role, name in (
                        ("gff", item.gff_name),
                        ("cds", item.cds_name),
                        ("pep", item.pep_name),
                        ("genome", item.genome_name),
                    ):
                        if role == "genome" and not name:
                            continue
                        if not name:
                            missing_files.append(f"{item.code}:{role}=<empty>")
                            continue
                        path = (item.directory / name).resolve()
                        try:
                            path.relative_to(item.directory.resolve())
                        except ValueError:
                            escaping_files.append(f"{item.code}:{role}={name}")
                            continue
                        if not path.is_file() or path.stat().st_size == 0:
                            missing_files.append(f"{item.code}:{role}={name}")
                checks.append(
                    DoctorCheck(
                        "inventory_paths_inside_species",
                        "FAIL" if escaping_files else "PASS",
                        ", ".join(escaping_files[:10]) if escaping_files else "all paths are local",
                    )
                )
                checks.append(
                    DoctorCheck(
                        "input_files",
                        "FAIL" if missing_files else "PASS",
                        ", ".join(missing_files[:10]) if missing_files else f"checked {species_count} species",
                    )
                )
            except (OSError, csv.Error, ValueError, SpeciesNamingError) as exc:
                checks.append(DoctorCheck("inventory_parse", "FAIL", str(exc)))

    if overrides.get("bash"):
        bash_candidates = (
            root.parent / "bin" / "bash",
            root / "bin" / "bash",
        )
        _executable_check(checks, "bash", overrides.get("bash", ""), "BASH", bash_candidates)
    if workflow in {"diamond", "full"}:
        _executable_check(
            checks,
            "diamond",
            overrides.get("diamond", ""),
            "DIAMOND",
            (),
        )
    if workflow == "blast":
        _executable_check(
            checks,
            "blastp",
            overrides.get("blastp", ""),
            "BLASTP",
            (),
        )
        _executable_check(
            checks,
            "makeblastdb",
            overrides.get("makeblastdb", ""),
            "MAKEBLASTDB",
            (),
        )
    if workflow in {"wgdi", "full"}:
        explicit_wgdi = overrides.get("wgdi", "").strip() or os.environ.get("WGDI", "").strip()
        wgdi_py: Path | None = None
        if explicit_wgdi:
            wgdi = _executable_check(
                checks,
                "wgdi",
                overrides.get("wgdi", ""),
                "WGDI",
                (root / "bin" / "wgdi", root.parent / "bin" / "wgdi"),
            )
            if wgdi:
                checks.append(
                    _wgdi_probe(
                        "wgdi_probe",
                        wgdi,
                        bash_executable=overrides.get("bash", ""),
                    )
                )
        else:
            from pgci_preprocess import wgdi_run

            entry = wgdi_run.WGDI_ENTRY
            try:
                wgdi_py = wgdi_run.resolve_python()
            except SystemExit as exc:
                checks.append(DoctorCheck("wgdi", "FAIL", str(exc)))
            else:
                if entry.is_file():
                    checks.append(DoctorCheck("wgdi", "PASS", f"{entry} ({wgdi_py})"))
                    checks.append(
                        _wgdi_probe(
                            "wgdi_probe",
                            str(entry),
                            python_executable=str(wgdi_py),
                        )
                    )
                else:
                    checks.append(DoctorCheck("wgdi", "FAIL", f"missing entry: {entry}"))
        checks.append(_check_pandas_version(wgdi_py, explicit_override=bool(explicit_wgdi)))
        muscle = _executable_check(
            checks,
            "muscle",
            overrides.get("muscle", ""),
            "WGDI_MUSCLE",
            (),
            legacy_env_name="MUSCLE",
        )
        if muscle:
            checks.append(_check_muscle_version(muscle))
        _executable_check(
            checks,
            "yn00",
            overrides.get("yn00", ""),
            "WGDI_YN00",
            (),
            legacy_env_name="YN00",
        )
        _executable_check(
            checks,
            "perl",
            overrides.get("perl", ""),
            "WGDI_PERL_BIN",
            (),
            legacy_env_name="PERL",
        )
        pal2nal = _find_pal2nal()
        if pal2nal is not None:
            checks.append(DoctorCheck("pal2nal", "PASS", str(pal2nal)))
        else:
            checks.append(
                DoctorCheck(
                    "pal2nal",
                    "WARN",
                    "not installed (required for -ks); run python tools/install_pal2nal.py (or pipeline/code/tools/install_pal2nal.py) or set WGDI_PAL2NAL",
                )
            )

    counts = {
        status: sum(1 for check in checks if check.status == status)
        for status in ("PASS", "WARN", "FAIL")
    }
    return {
        "status": "FAIL" if counts["FAIL"] else "WARN" if counts["WARN"] else "PASS",
        "project_root": str(root),
        "workflow": workflow,
        "species_count": species_count,
        "counts": counts,
        "toolchain": toolchain_report(["gffread", "blastp", "makeblastdb", "diamond"]),
        "diamond_settings": {
            "evalue": os.environ.get("DIAMOND_EVALUE", "1e-5"),
            "sensitivity": os.environ.get("DIAMOND_SENSITIVITY", "very-sensitive"),
        },
        "checks": [check.as_dict() for check in checks],
    }
