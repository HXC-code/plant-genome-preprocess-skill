"""Standalone data inspection and single-species preprocessing commands.

These commands allow any user or AI agent to inspect an unknown directory
structure and normalize raw genomic data (GFF/GTF/GBFF + FASTA) into a
validated WGDI four-file bundle without requiring a pre-existing project
scaffold, numeric show_id, or lab workbook.
"""

from __future__ import annotations

import argparse
import json
import os
import re
import shutil
import sys
import tempfile
from pathlib import Path
from typing import Any

from pgci_preprocess import gffread_extract
from pgci_preprocess.annotation_convert import ConversionError, convert_annotation
from pgci_preprocess.input_router import (
    InputRoutingError,
    _fasta_preview,
    route_annotation,
)
from pgci_preprocess.misnamed import scan as scan_misnamed
from pgci_preprocess.organelle import MT_MIN_CORE_GENES
from pgci_preprocess.pipeline import (
    PipelineFailure,
    PipelineOptions,
    SpeciesInput,
    _validate_bundle,
    process_species,
)
from pgci_preprocess.readiness import extract_qc_readiness
from pgci_preprocess.scan import SUFFIXES as BUNDLE_SUFFIXES
from pgci_preprocess.scan import _is_bundle_dir, discover_species
from pgci_preprocess.sequence_extract import (
    SequenceExtractionError,
    extract_cds_pep_from_gff,
)
from pgci_preprocess.species_codegen import derive_code

CDS_BEARING_FORMATS = {"standard", "transcript_only", "gene_cds_direct"}

_ARCHIVE_SUFFIXES = {".gz", ".bz2", ".xz", ".zip"}
_FASTA_SUFFIXES = {".fa", ".fasta", ".fna", ".faa", ".fas"}
_ANNOTATION_SUFFIXES = {".gff", ".gff3", ".gtf", ".gbff", ".gbk", ".gb", ".genbank"}
_RNA_NAME_RE = re.compile(r"(?:^|[._-])(?:rna|ncrna|trna|rrna|mrna)(?:[._-]|$)|rna_from_genomic")
_PEP_NAME_RE = re.compile(r"(?:^|[._-])(?:protein|pep|pro|faa)(?:[._-]|$)")
_CDS_NAME_RE = re.compile(r"(?:^|[._-])(?:cds|cdna)(?:[._-]|$)")
_GENOME_NAME_RE = re.compile(r"(?:^|[._-])(?:genome|genomic|assembly|chromosome|scaffold|top)(?:[._-]|$)")


def _strip_compression_suffix(path: Path) -> Path:
    name = path.name
    lowered = name.casefold()
    if lowered.endswith(".txt"):
        name = name[:-4]
        lowered = name.casefold()
    for suffix in _ARCHIVE_SUFFIXES:
        if lowered.endswith(suffix):
            return Path(name[: -len(suffix)])
    return Path(name)


def _classify_fasta_role(path: Path) -> tuple[str, str]:
    """Return (role_or_unknown, fasta_kind) for a file."""
    kind, _first_id = _fasta_preview(path)
    if kind not in {"nucleotide_fasta", "protein_fasta", "fasta"}:
        return ("not_fasta", kind)
    lowered = path.name.casefold()
    if _RNA_NAME_RE.search(lowered):
        return ("rna", kind)
    if kind == "protein_fasta" or _PEP_NAME_RE.search(lowered) or _strip_compression_suffix(path).suffix.casefold() == ".faa":
        if kind == "nucleotide_fasta" and not _PEP_NAME_RE.search(lowered):
            return ("genome_or_cds", kind)
        return ("pep", kind)
    if _CDS_NAME_RE.search(lowered):
        return ("cds", kind)
    if _GENOME_NAME_RE.search(lowered) or _strip_compression_suffix(path).suffix.casefold() == ".fna":
        return ("genome", kind)
    return ("nucleotide_ambiguous", kind)


def _derive_safe_code(species: str, explicit_code: str = "") -> str:
    code = explicit_code.strip()
    if code:
        cleaned = re.sub(r"[^A-Za-z0-9_]", "", code)
        if not cleaned:
            raise ValueError(f"invalid species code: {explicit_code!r}")
        return cleaned
    try:
        return derive_code(species)
    except ValueError:
        letters = "".join(re.findall(r"[A-Za-z0-9]+", species))
        if len(letters) >= 3:
            return letters[0].upper() + letters[1:3].lower()
        if letters:
            return letters.capitalize()
        raise ValueError(f"cannot derive species code from {species!r}; pass --code explicitly")


def _inspect_raw_folder(folder: Path) -> dict[str, Any]:
    """Inspect a single directory (non-recursive) for raw annotation/sequence files."""
    files = sorted(path for path in folder.iterdir() if path.is_file() and not path.name.startswith("."))
    annotations: list[dict[str, str]] = []
    sequences: list[dict[str, str]] = []
    other: list[str] = []

    for path in files:
        base_suffix = _strip_compression_suffix(path).suffix.casefold()
        handled = False
        if base_suffix in _ANNOTATION_SUFFIXES or path.suffix.casefold() in {".txt", ".md"}:
            try:
                route = route_annotation(path)
                if route.route != "metadata_only":
                    annotations.append(
                        {
                            "file": path.name,
                            "path": str(path),
                            "format": route.content_format,
                            "route": route.route,
                            "note": route.note,
                        }
                    )
                    handled = True
            except InputRoutingError:
                pass
        if not handled and (base_suffix in _FASTA_SUFFIXES or path.suffix.casefold() in {".txt", ".md"} or base_suffix == ".fa"):
            try:
                role, kind = _classify_fasta_role(path)
                if role != "not_fasta":
                    sequences.append(
                        {
                            "file": path.name,
                            "path": str(path),
                            "role_guess": role,
                            "fasta_kind": kind,
                        }
                    )
                    handled = True
            except InputRoutingError:
                pass
        if not handled:
            # Fallback: try annotation content sniffing regardless of suffix
            try:
                route = route_annotation(path)
                if route.route != "metadata_only":
                    annotations.append(
                        {
                            "file": path.name,
                            "path": str(path),
                            "format": route.content_format,
                            "route": route.route,
                            "note": route.note,
                        }
                    )
                    handled = True
            except InputRoutingError:
                pass
        if not handled:
            other.append(path.name)

    misnamed = [
        {
            "file": item.path.name,
            "kind": item.kind,
            "suggested_name": item.suggested_name,
        }
        for item in scan_misnamed(folder)
        if item.path.parent == folder
    ]

    has_gbff = any(item["route"] == "convert_gbff" for item in annotations)
    has_gtf = any(item["route"] == "convert_gtf" for item in annotations)
    has_coding_gff = any(
        item["route"] == "direct_gff" and item["format"] in CDS_BEARING_FORMATS
        for item in annotations
    )
    has_any_gff = any(item["route"] == "direct_gff" for item in annotations)
    has_cds = any(item["role_guess"] == "cds" for item in sequences)
    has_pep = any(item["role_guess"] == "pep" for item in sequences)
    has_genome = any(item["role_guess"] == "genome" for item in sequences)

    if has_any_gff and has_cds and has_pep:
        action = "needs_preprocess_complete_bundle"
    elif has_gtf and (has_genome or (has_cds and has_pep)):
        action = "needs_preprocess_gtf"
    elif has_coding_gff and has_genome:
        action = "needs_preprocess_derive_from_genome"
    elif has_gbff:
        action = "needs_preprocess_gbff"
    else:
        action = "incomplete"

    return {
        "directory": str(folder),
        "annotations": annotations,
        "sequences": sequences,
        "misnamed": misnamed,
        "other_files_count": len(other),
        "recommended_action": action,
    }


def inspect_path(target: Path) -> dict[str, Any]:
    """Inspect a file or directory for ready WGDI bundles and raw genomic inputs."""
    resolved = target.resolve()
    if not resolved.exists():
        raise FileNotFoundError(f"path does not exist: {resolved}")

    if resolved.is_file():
        raw_info = _inspect_raw_folder(resolved.parent)
        raw_info["annotations"] = [
            item for item in raw_info["annotations"] if Path(item["path"]).resolve() == resolved
        ]
        raw_info["sequences"] = [
            item for item in raw_info["sequences"] if Path(item["path"]).resolve() == resolved
        ]
        return {
            "path": str(resolved),
            "kind": "file",
            "ready_bundles": [],
            "raw_directories": [raw_info],
            "recommended_action": raw_info["recommended_action"],
        }

    ready_bundles: list[dict[str, Any]] = []
    try:
        discovered = discover_species(resolved)
    except SystemExit:
        discovered = []
    for item in discovered:
        bundle_path = Path(item["bundle"])
        qc_file = bundle_path / f"{item['code']}.qc.json"
        ready = ""
        species_name = item["latin"]
        if qc_file.is_file():
            try:
                qc_data = json.loads(qc_file.read_text(encoding="utf-8"))
            except (OSError, ValueError):
                qc_data = {}
            if isinstance(qc_data, dict):
                ready = extract_qc_readiness(qc_data)
                if isinstance(qc_data.get("species"), str) and qc_data["species"]:
                    species_name = qc_data["species"]
        ready_bundles.append(
            {
                "code": item["code"],
                "order_dir": item["order_dir"],
                "species": species_name,
                "bundle": str(bundle_path),
                "wgdi_ready": ready or "unknown",
            }
        )

    bundle_dirs = {Path(b["bundle"]).resolve() for b in ready_bundles}
    raw_dirs: list[dict[str, Any]] = []

    def maybe_inspect(directory: Path) -> None:
        if directory.resolve() in bundle_dirs or _is_bundle_dir(directory):
            return
        info = _inspect_raw_folder(directory)
        if info["annotations"] or info["sequences"] or info["misnamed"]:
            raw_dirs.append(info)

    maybe_inspect(resolved)
    for child in sorted(resolved.iterdir()):
        if child.is_dir() and not child.name.startswith("."):
            maybe_inspect(child)

    if ready_bundles and not raw_dirs:
        overall_action = "ready_for_wgdi"
    elif raw_dirs:
        overall_action = raw_dirs[0]["recommended_action"]
    elif ready_bundles:
        overall_action = "ready_for_wgdi"
    else:
        overall_action = "empty_or_unrecognized"

    return {
        "path": str(resolved),
        "kind": "directory",
        "ready_bundles": ready_bundles,
        "raw_directories": raw_dirs,
        "recommended_action": overall_action,
    }


def _stage_file(source: Path, destination: Path) -> None:
    destination.parent.mkdir(parents=True, exist_ok=True)
    if destination.exists():
        destination.unlink()
    try:
        os.link(source, destination)
    except OSError:
        shutil.copy2(source, destination)


def _discover_inputs_in_dir(input_dir: Path) -> dict[str, Path]:
    """Auto-discover raw roles inside ``input_dir``; fail loudly on ambiguity."""
    if not input_dir.is_dir():
        raise ValueError(f"input directory does not exist: {input_dir}")
    info = _inspect_raw_folder(input_dir)
    annotations = info["annotations"]
    sequences = info["sequences"]

    selected: dict[str, Path] = {}
    gbffs = [Path(a["path"]) for a in annotations if a["route"] == "convert_gbff"]
    non_gbffs = [Path(a["path"]) for a in annotations if a["route"] in {"direct_gff", "convert_gtf"}]

    if len(non_gbffs) == 1:
        selected["gff"] = non_gbffs[0]
    elif len(non_gbffs) > 1:
        raise ValueError(
            "multiple annotation files found in input-dir; specify --gff explicitly: "
            + ", ".join(p.name for p in non_gbffs)
        )

    if len(gbffs) == 1:
        selected["gbff"] = gbffs[0]
    elif len(gbffs) > 1:
        raise ValueError(
            "multiple GBFF files found in input-dir; specify --gbff explicitly: "
            + ", ".join(p.name for p in gbffs)
        )

    for role in ("cds", "pep", "genome"):
        matches = [Path(s["path"]) for s in sequences if s["role_guess"] == role]
        if len(matches) == 1:
            selected[role] = matches[0]
        elif len(matches) > 1:
            raise ValueError(
                f"multiple {role} candidates found in input-dir; specify --{role} explicitly: "
                + ", ".join(p.name for p in matches)
            )
    return selected


def _derive_cds_pep(
    genome_path: Path,
    gff_path: Path,
    cds_out: Path,
    pep_out: Path,
    backend: str,
) -> None:
    if backend == "python":
        extract_cds_pep_from_gff(genome_path, gff_path, cds_out, pep_out)
        return
    if backend == "gffread":
        gffread_extract.extract_with_gffread(genome_path, gff_path, cds_out, pep_out)
        return
    try:
        extract_cds_pep_from_gff(genome_path, gff_path, cds_out, pep_out)
    except SequenceExtractionError:
        if gffread_extract.available():
            gffread_extract.extract_with_gffread(genome_path, gff_path, cds_out, pep_out)
        else:
            raise


def preprocess_single_species(
    *,
    species: str,
    code: str,
    output_dir: Path,
    input_dir: Path | None = None,
    gff: Path | None = None,
    cds: Path | None = None,
    pep: Path | None = None,
    genome: Path | None = None,
    gbff: Path | None = None,
    min_genes_per_sequence: int = 500,
    min_length_bp_per_sequence: int = 10_000_000,
    coverage: float = 0.90,
    max_sequences: int = 200,
    exclude_scaffolds: bool = False,
    require_complete_cds: bool = False,
    overwrite: bool = False,
    write_reports: bool = False,
    extract_backend: str = "auto",
    organelle_pattern: str = "",
    no_organelle_inference: bool = False,
    organelle_mt_min_genes: int = MT_MIN_CORE_GENES,
) -> dict[str, Any]:
    """Normalize raw genome files for one species into a validated WGDI 4-file bundle."""
    resolved_code = _derive_safe_code(species, code)
    discovered: dict[str, Path] = {}
    if input_dir is not None:
        discovered = _discover_inputs_in_dir(input_dir.resolve())

    gff_path = gff.resolve() if gff is not None else discovered.get("gff")
    cds_path = cds.resolve() if cds is not None else discovered.get("cds")
    pep_path = pep.resolve() if pep is not None else discovered.get("pep")
    genome_path = genome.resolve() if genome is not None else discovered.get("genome")
    gbff_path = gbff.resolve() if gbff is not None else discovered.get("gbff")

    output_dir = output_dir.resolve()
    output_dir.mkdir(parents=True, exist_ok=True)

    with tempfile.TemporaryDirectory(prefix=f".pgci_prep_{resolved_code}_") as tmp_dir:
        staging = Path(tmp_dir)
        bundle_stage = staging / "inputs"
        bundle_stage.mkdir(parents=True, exist_ok=True)

        if gbff_path is not None and (gff_path is None or cds_path is None or pep_path is None):
            converted = convert_annotation(
                gbff_path,
                staging / "gbff_out",
                fmt="gbff",
                prefix=resolved_code,
                overwrite=True,
                include_genome=(genome_path is None),
            )
            if not converted.complete or "gff" not in converted.outputs:
                raise ConversionError(f"GBFF conversion incomplete for {gbff_path}")
            gff_path = gff_path or converted.outputs["gff"]
            cds_path = cds_path or converted.outputs.get("cds")
            pep_path = pep_path or converted.outputs.get("pep")
            if genome_path is None and "genome" in converted.outputs:
                genome_path = converted.outputs["genome"]

        if gff_path is None:
            raise ValueError("missing annotation input: provide --gff, --gbff, or an --input-dir containing GFF/GTF/GBFF")

        route = route_annotation(gff_path)
        if route.route == "convert_gtf":
            converted = convert_annotation(
                gff_path,
                staging / "gtf_out",
                fmt="gtf",
                prefix=resolved_code,
                overwrite=True,
                include_genome=False,
            )
            if not converted.complete or "gff" not in converted.outputs:
                raise ConversionError(f"GTF conversion incomplete for {gff_path}")
            gff_path = converted.outputs["gff"]
            route = route_annotation(gff_path)

        if cds_path is None or pep_path is None:
            if genome_path is None:
                raise ValueError(
                    "missing CDS/PEP FASTA files and no --genome FASTA provided for derivation"
                )
            if route.content_format not in CDS_BEARING_FORMATS:
                raise ValueError(
                    f"annotation format {route.content_format!r} has no CDS rows; cannot derive CDS/PEP from genome"
                )
            derived_dir = staging / "derived"
            derived_dir.mkdir(parents=True, exist_ok=True)
            derived_cds = derived_dir / f"{resolved_code}.derived.cds.fa"
            derived_pep = derived_dir / f"{resolved_code}.derived.pep.fa"
            _derive_cds_pep(genome_path, gff_path, derived_cds, derived_pep, extract_backend)
            cds_path = derived_cds
            pep_path = derived_pep

        staged_gff = bundle_stage / gff_path.name
        staged_cds = bundle_stage / cds_path.name
        staged_pep = bundle_stage / pep_path.name
        _stage_file(gff_path, staged_gff)
        _stage_file(cds_path, staged_cds)
        _stage_file(pep_path, staged_pep)
        staged_genome_name = ""
        if genome_path is not None:
            staged_genome = bundle_stage / genome_path.name
            _stage_file(genome_path, staged_genome)
            staged_genome_name = staged_genome.name

        species_input = SpeciesInput(
            show_id="",
            code=resolved_code,
            species=species,
            order="",
            family="",
            directory=bundle_stage,
            gff_name=staged_gff.name,
            cds_name=staged_cds.name,
            pep_name=staged_pep.name,
            genome_name=staged_genome_name,
            accession="",
        )
        options = PipelineOptions(
            project_root=output_dir,
            analysis_dirname=".",
            write_reports=write_reports,
            write_qc=True,
            min_genes_per_sequence=min_genes_per_sequence,
            min_length_bp_per_sequence=min_length_bp_per_sequence,
            target_gene_coverage=coverage,
            max_sequences=max_sequences,
            require_complete_cds=require_complete_cds,
            exclude_scaffolds=exclude_scaffolds,
            overwrite=overwrite,
            organelle_pattern=organelle_pattern,
            infer_organelles=not no_organelle_inference,
            organelle_mt_min_genes=organelle_mt_min_genes,
        )
        result = process_species(species_input, options)

    bundle_dir = output_dir / resolved_code
    if result.get("status") in {"OK", "SKIPPED"}:
        validation = _validate_bundle(
            bundle_dir / f"{resolved_code}.new.gff",
            bundle_dir / f"{resolved_code}.lens",
            bundle_dir / f"{resolved_code}.cds",
            bundle_dir / f"{resolved_code}.pep",
        )
        result["bundle"] = str(bundle_dir)
        result["validated_genes"] = validation.get("n_genes", 0)
        result["validated_sequences"] = validation.get("n_sequences", 0)
    return result


def inspect_main(argv: list[str] | None = None) -> int:
    """CLI for ``python -m pgci_preprocess inspect``."""
    parser = argparse.ArgumentParser(
        description="只读探查未知数据目录或文件：识别已生成的 WGDI 四件套或原始基因组/注释文件。"
    )
    parser.add_argument("--path", type=Path, required=True, help="待探查的目录或文件路径")
    parser.add_argument("--json", action="store_true", help="以 JSON 格式输出结构化结果")
    args = parser.parse_args(argv)

    try:
        report = inspect_path(args.path)
    except FileNotFoundError as exc:
        if args.json:
            print(json.dumps({"error": str(exc)}, ensure_ascii=False, indent=2))
        else:
            print(f"ERROR: {exc}", file=sys.stderr)
        return 2

    if args.json:
        print(json.dumps(report, ensure_ascii=False, indent=2))
        return 0

    print(f"Path: {report['path']} ({report['kind']})")
    print(f"Recommended next step: {report['recommended_action']}")
    bundles = report["ready_bundles"]
    if bundles:
        print(f"\nReady WGDI bundles ({len(bundles)}):")
        for item in bundles:
            order_label = f"{item['order_dir']}/" if item["order_dir"] else ""
            print(
                f"  - {order_label}{item['code']} ({item['species']}) "
                f"ready={item['wgdi_ready']} -> {item['bundle']}"
            )
    raw_dirs = report["raw_directories"]
    if raw_dirs:
        print(f"\nRaw genomic directories ({len(raw_dirs)}):")
        for entry in raw_dirs:
            print(f"  [{entry['recommended_action']}] {entry['directory']}")
            for anno in entry["annotations"]:
                print(f"    annotation: {anno['file']} (format={anno['format']}, route={anno['route']})")
            for seq in entry["sequences"]:
                print(f"    sequence:   {seq['file']} (role={seq['role_guess']}, kind={seq['fasta_kind']})")
            for bad in entry["misnamed"]:
                print(f"    misnamed:   {bad['file']} -> {bad['suggested_name']} ({bad['kind']})")
    if not bundles and not raw_dirs:
        print("\nNo WGDI bundles or recognized genomic inputs found.")
    return 0


def preprocess_species_main(argv: list[str] | None = None) -> int:
    """CLI for ``python -m pgci_preprocess preprocess-species``."""
    parser = argparse.ArgumentParser(
        description="单物种独立预处理：从原始 GFF/GTF/GBFF/FASTA 生成经校验的 WGDI 四件套，无需项目模板或 Excel。"
    )
    parser.add_argument("--species", required=True, help="物种拉丁名，例如 \"Arabidopsis thaliana\"")
    parser.add_argument("--code", default="", help="输出物种缩写（默认按拉丁名自动生成 3+ 字母缩写）")
    parser.add_argument("--output-dir", type=Path, required=True, help="输出根目录（产出落到 <output-dir>/<Code>/）")
    parser.add_argument("--input-dir", type=Path, default=None, help="原始文件所在目录（自动识别 GFF/GTF/GBFF/CDS/PEP/genome）")
    parser.add_argument("--gff", type=Path, default=None, help="显式指定 GFF/GFF3/GTF 文件")
    parser.add_argument("--cds", type=Path, default=None, help="显式指定 CDS FASTA 文件")
    parser.add_argument("--pep", type=Path, default=None, help="显式指定蛋白 PEP FASTA 文件")
    parser.add_argument("--genome", type=Path, default=None, help="显式指定基因组 FASTA 文件（无 CDS/PEP 时用于派生）")
    parser.add_argument("--gbff", type=Path, default=None, help="显式指定 GBFF/GenBank 文件")
    parser.add_argument("--min-genes-per-sequence", type=int, default=500)
    parser.add_argument("--min-length-bp-per-sequence", type=int, default=10_000_000)
    parser.add_argument("--coverage", type=float, default=0.90)
    parser.add_argument("--max-sequences", type=int, default=200)
    parser.add_argument("--exclude-scaffolds", action="store_true")
    parser.add_argument("--require-complete-cds", action="store_true")
    parser.add_argument("--overwrite", action="store_true")
    parser.add_argument("--write-reports", action="store_true")
    parser.add_argument("--extract-backend", choices=["auto", "python", "gffread"], default="auto")
    parser.add_argument("--organelle-pattern", default="")
    parser.add_argument("--no-organelle-inference", action="store_true")
    parser.add_argument("--organelle-mt-min-genes", type=int, default=MT_MIN_CORE_GENES)
    parser.add_argument("--json", action="store_true")
    args = parser.parse_args(argv)

    if args.input_dir is None and args.gff is None and args.gbff is None:
        parser.error("必须提供 --input-dir，或显式提供 --gff / --gbff")
    if args.organelle_mt_min_genes < 1:
        parser.error("--organelle-mt-min-genes must be >= 1")

    try:
        result = preprocess_single_species(
            species=args.species,
            code=args.code,
            output_dir=args.output_dir,
            input_dir=args.input_dir,
            gff=args.gff,
            cds=args.cds,
            pep=args.pep,
            genome=args.genome,
            gbff=args.gbff,
            min_genes_per_sequence=args.min_genes_per_sequence,
            min_length_bp_per_sequence=args.min_length_bp_per_sequence,
            coverage=args.coverage,
            max_sequences=args.max_sequences,
            exclude_scaffolds=args.exclude_scaffolds,
            require_complete_cds=args.require_complete_cds,
            overwrite=args.overwrite,
            write_reports=args.write_reports,
            extract_backend=args.extract_backend,
            organelle_pattern=args.organelle_pattern,
            no_organelle_inference=args.no_organelle_inference,
            organelle_mt_min_genes=args.organelle_mt_min_genes,
        )
    except (
        ValueError,
        ConversionError,
        SequenceExtractionError,
        InputRoutingError,
        PipelineFailure,
        OSError,
    ) as exc:
        if args.json:
            print(json.dumps({"status": "ERROR", "detail": str(exc)}, ensure_ascii=False, indent=2))
        else:
            print(f"ERROR: {exc}", file=sys.stderr)
        return 1

    ok = result.get("status") in {"OK", "SKIPPED"}
    if args.json:
        print(json.dumps(result, ensure_ascii=False, indent=2))
    else:
        print(
            f"[{result.get('status')}] code={result.get('code')} "
            f"genes={result.get('n_wgdi_genes', '')} "
            f"seqs={result.get('n_wgdi_sequences', '')} "
            f"ready={result.get('wgdi_ready', '')} "
            f"bundle={result.get('bundle', '')}"
        )
        if not ok:
            print(f"reason={result.get('reason', '')} detail={result.get('detail', '')}", file=sys.stderr)
    return 0 if ok else 1


def _validate_bundle_exists(bundle: Path, code: str) -> bool:
    return all((bundle / f"{code}{suffix}").is_file() for suffix in BUNDLE_SUFFIXES)
