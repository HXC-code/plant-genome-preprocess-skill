from __future__ import annotations

import argparse
import csv
import json
import re
import shutil
import sys
import tempfile
import time
from pathlib import Path

import openpyxl

LAB_ROOT = Path(__file__).resolve().parent.parent
RAW_ROOT = LAB_ROOT / "01_data"
OUTPUT_ROOT = LAB_ROOT / "02_processed_data"
WORKBOOK = LAB_ROOT / "species list_黄贤程_207_缺陷标注.xlsx"
SHEET_NAME = "黄贤程_207缺陷标注"
# How far to scan for the ``show_id`` header row before giving up.
HEADER_SCAN_ROWS = 30
# Upper bound on GFF/genome pairings tried per species during derivation.
MAX_DERIVE_ATTEMPTS = 6
PIPELINE_ROOT = Path(__file__).resolve().parent / "pipeline" / "code"
NAMES_PATH = PIPELINE_ROOT / "resources" / "species_abbreviations.tsv"
SOURCE_ROOT = PIPELINE_ROOT / "src"
if str(SOURCE_ROOT) not in sys.path:
    sys.path.insert(0, str(SOURCE_ROOT))

from pgci_preprocess.pipeline import (  # noqa: E402
    PipelineFailure,
    PipelineOptions,
    SpeciesInput,
    _validate_bundle,
    load_format_exceptions,
    process_species,
)
from pgci_preprocess.annotation_convert import (  # noqa: E402
    ConversionError,
    convert_annotation,
)
from pgci_preprocess.gff_formats import (  # noqa: E402
    GffFormatError,
    detect_gff_format,
)
from pgci_preprocess.legacy_convert import (  # noqa: E402
    CDS_RE,
    GFF_RE,
    PEP_RE,
    find_bundle_files,
)
from pgci_preprocess.sequence_extract import (  # noqa: E402
    SequenceExtractionError,
    extract_cds_pep_from_gff,
)


ACCESSION_PREFIX_RE = re.compile(
    r"^((?:GC[AF]_\d+\.\d+|GWH[A-Z0-9]+(?:\.\d+)?))",
    re.IGNORECASE,
)

# Raw GenBank/GenBank-flat-file records carry genome, CDS and protein in one file.
GBFF_RE = re.compile(
    r"\.(?:gbff|gbk|gb|genbank)(?:\.(?:gz|bz2|xz|zip))?$",
    re.IGNORECASE,
)
# Genome FASTA suffixes.  CDS/PEP-like names are filtered out separately.
GENOME_RE = re.compile(
    r"\.(?:fna|fa|fasta|fas|fa\.dna)(?:\.(?:gz|bz2|xz|zip))?$",
    re.IGNORECASE,
)
CDS_OR_PEP_NAME_RE = re.compile(r"cds|cdna|protein|pep|\.pro\.|\.faa")
# NCBI ships ``*_rna_from_genomic.fna.gz`` beside the genome.  It is nucleotide
# FASTA but carries RNA records, so it must never be treated as the assembly.
# Boundary anchors keep species names such as ``Alternanthera`` from matching.
RNA_NAME_RE = re.compile(
    r"(?:^|[._-])(?:rna|ncrna|trna|rrna|mrna)(?:[._-]|$)|rna_from_genomic"
)
GENOME_NAME_HINT_RE = re.compile(r"genome|genomic|assembly|chromosome|scaffold|\btop")
# GFF structures that actually carry CDS rows; genome-based derivation needs one.
CDS_BEARING_FORMATS = {"standard", "transcript_only", "gene_cds_direct"}


# Current, audited source bundle for complete species that do not already have
# a valid four-file output. Paths are relative to each species directory.
SOURCE_OVERRIDES: dict[str, tuple[str, str, str]] = {
    "4": (
        "Abrus_cantoniensis.gff3",
        "Abrus_cantoniensis.cds.fa",
        "Abrus_cantoniensis.pep.fa",
    ),
    "125": (
        "alt_annotation/Aeschynomene_evenia.gff.gz",
        "alt_annotation/Aeschynomene_evenia.cds.fa.gz",
        "alt_annotation/Aeschynomene_evenia.pro.fa.gz",
    ),
    "137": (
        "associated_files/Albizia_julibrissin_scaffolds_v1_genes.gff.gz",
        "associated_files/Albizia_julibrissin_scaffold.cds.gz",
        "associated_files/Albizia_julibrissin_scaffold.pep.gz",
    ),
    "203": (
        "alt_annotation/Amphicarpaea_edgeworthii.gff.gz",
        "alt_annotation/Amphicarpaea_edgeworthii.cds.fa.gz",
        "alt_annotation/Amphicarpaea_edgeworthii.pro.fa.gz",
    ),
    "485": (
        "Aristolochia_contorta.simple5.gff",
        "Aristolochia_contorta.cds.fa",
        "Aristolochia_contorta.pep.fa",
    ),
    "487": (
        "alt_annotation/487_Aristolochia_manshuriensis.gff3.gz",
        "alt_annotation/487_Aristolochia_manshuriensis.cds.fa.gz",
        "alt_annotation/487_Aristolochia_manshuriensis.pep.fa.gz",
    ),
    "512": (
        "Astragalus_alpinus.simple5.gff",
        "Astragalus_alpinus.cds.fa",
        "Astragalus_alpinus.pep.fa",
    ),
    "1121": (
        "carob_genome.gff3.gz",
        "Ceratonia_siliqua.cds.fa",
        "Ceratonia_siliqua.pep.fa",
    ),
    "1500": (
        "alt_annotation/Cryptocoryne_crispatula.gff.gz",
        "alt_annotation/Cryptocoryne_crispatula.cds.fa.gz",
        "alt_annotation/Cryptocoryne_crispatula.pro.fa.gz",
    ),
    "1608": (
        "alt_annotation/Cymodocea_nodosa.gff.gz",
        "alt_annotation/Cymodocea_nodosa.cds.fa.gz",
        "alt_annotation/Cymodocea_nodosa.pro.fa.gz",
    ),
    "1624": (
        "associated_files/dc.gff3",
        "associated_files/dc.cds",
        "associated_files/Dcan_protein.fa",
    ),
    "2181": (
        "glycy.G1267.gnm1.ann1.HRFD.gene_models_main.gff3.gz",
        "Glycine_cyrtoloba.cds.fa",
        "Glycine_cyrtoloba.pep.fa",
    ),
    "2222": (
        "glysy.G1300.gnm1.ann1.RRK6.gene_models_main.gff3.gz",
        "Glycine_syndetika.cds.fa",
        "Glycine_syndetika.pep.fa",
    ),
    "2578": (
        "Inga_oerstediana.simple5.gff",
        "Inga_oerstediana.cds.fa",
        "Inga_oerstediana.pep.fa",
    ),
    "2718": (
        "alt_annotation/Lemna_minuta.gff.gz",
        "alt_annotation/Lemna_minuta.cds.fa.gz",
        "alt_annotation/Lemna_minuta.pro.fa.gz",
    ),
    "2740": (
        "associated_files/Leucaena_leucocephala_scaffolds_v1_genes.chrmapped.gff.gz",
        "associated_files/Leucaena_leucocephala_scaffold.cds.gz",
        "associated_files/Leucaena_leucocephala_scaffold.pep.gz",
    ),
    "2823": (
        "associated_files/Lupinus_cosentinii_annotation.gff",
        "associated_files/Lupinus_cosentinii.filtered.cds.fa",
        "associated_files/Lupinus_cosentinii.filtered.pep.fa",
    ),
    "2824": (
        "associated_files/Lupinus_digiatus_annotation.gff",
        "associated_files/Lupinus_digitatus.filtered.cds.fa",
        "associated_files/Lupinus_digitatus.filtered.pep.fa",
    ),
    "2847": (
        "associated_files/Macrotyloma_geocarpum.annotation.gff3.gz",
        "associated_files/Macrotyloma_geocarpum.cds-transcripts.fa.gz",
        "associated_files/Macrotyloma_geocarpum.proteins.fa.gz",
    ),
    "2986": (
        "Medicago_arabica.simple5.gff",
        "Medicago_arabica.cds.fa",
        "Medicago_arabica.pep.fa",
    ),
    "2989": (
        "Medicago_lupulina.simple5.gff",
        "Medicago_lupulina.cds.fa",
        "Medicago_lupulina.pep.fa",
    ),
    "3012": (
        "associated_files/CMX.protein.gff",
        "associated_files/CMX.cds.fa",
        "associated_files/CMX.protein.fa",
    ),
    "3178": (
        "associated_files/ppa_v2.asm.genes.gff",
        "associated_files/ppa_v2.asm.CDS.fasta",
        "associated_files/ppa_v2.asm.proteins.fasta",
    ),
    "3231": (
        "alt_annotation/Nissolia_schottii.gff.gz",
        "alt_annotation/Nissolia_schottii.cds.fa.gz",
        "alt_annotation/Nissolia_schottii.pro.fa.gz",
    ),
    "4029": (
        "alt_annotation/Oxytropis_ochrocephala.gff.gz",
        "alt_annotation/Oxytropis_ochrocephala.cds.fa.gz",
        "alt_annotation/Oxytropis_ochrocephala.pro.fa.gz",
    ),
    "4301": (
        "Piper_nigrum.simple5.gff",
        "Piper_nigrum.cds.fa",
        "Piper_nigrum.pep.fa",
    ),
    "4562": (
        "alt_annotation/Pterocarpus_macrocarpus.gff.gz",
        "alt_annotation/Pterocarpus_macrocarpus.cds.fa.gz",
        "alt_annotation/Pterocarpus_macrocarpus.pro.fa.gz",
    ),
    "4563": (
        "alt_annotation/Pterocarpus_santalinus.gff.gz",
        "alt_annotation/Pterocarpus_santalinus.cds.fa.gz",
        "alt_annotation/Pterocarpus_santalinus.pro.fa.gz",
    ),
    "4579": (
        "Pueraria_montana.simple5.gff",
        "Pueraria_montana.cds.fa",
        "Pueraria_montana.pep.fa",
    ),
    "4770": (
        "alt_annotation/Robinia_pseudoacacia.gff.gz",
        "alt_annotation/Robinia_pseudoacacia.cds.fa.gz",
        "alt_annotation/Robinia_pseudoacacia.pro.fa.gz",
    ),
    "4956": (
        "Senna_siamea.simple5.gff",
        "Senna_siamea.cds.fa",
        "Senna_siamea.pep.fa",
    ),
    "4974": (
        "4974_Sesbania_cannabina.gff3",
        "4974_Sesbania_cannabina.cds.fa",
        "4974_Sesbania_cannabina.pep.fa",
    ),
    "5361": (
        "Sophora_flavescens.simple5.gff",
        "Sophora_flavescens.cds.fa",
        "Sophora_flavescens.pep.fa",
    ),
    "5364": (
        "Sophora_koreensis.simple5.gff",
        "Sophora_koreensis.cds.fa",
        "Sophora_koreensis.pep.fa",
    ),
    "5614": (
        "alt_annotation/5614_Trifolium_alexandrinum.gff3.gz",
        "alt_annotation/5614_Trifolium_alexandrinum.cds.fa.gz",
        "alt_annotation/5614_Trifolium_alexandrinum.pep.fa.gz",
    ),
    "5617": (
        "Trifolium_occidentale.simple5.gff",
        "Trifolium_occidentale.cds.fa",
        "Trifolium_occidentale.pep.fa",
    ),
    "5751": (
        "alt_annotation/Vicia_sativa.gff.gz",
        "alt_annotation/Vicia_sativa.cds.fa.gz",
        "alt_annotation/Vicia_sativa.pro.fa.gz",
    ),
    "5752": (
        "associated_files/Vsam.gff",
        "associated_files/Vsam_cds.fa",
        "associated_files/Vsam_derived.pep.fa",
    ),
    "5758": (
        "alt_annotation/Vigna_hirtella.gff.gz",
        "alt_annotation/Vigna_hirtella.cds.fa.gz",
        "alt_annotation/Vigna_hirtella.pro.fa.gz",
    ),
    "5905": (
        "Zantedeschia_elliottiana.simple5.gff",
        "Zantedeschia_elliottiana.cds.fa",
        "Zantedeschia_elliottiana.pep.fa",
    ),
}


GTF_SOURCES: dict[str, tuple[str, str, str]] = {
    "2823": (
        "associated_files/Lupinus_cosentinii_annotation.gff",
        "associated_files/Lupinus_cosentinii.filtered.cds.fa",
        "associated_files/Lupinus_cosentinii.filtered.pep.fa",
    ),
    "2824": (
        "associated_files/Lupinus_digiatus_annotation.gff",
        "associated_files/Lupinus_digitatus.filtered.cds.fa",
        "associated_files/Lupinus_digitatus.filtered.pep.fa",
    ),
}

# Explicit temporary exceptions for complete species whose fragmented assemblies
# contain no nuclear sequence longer than 10 Mb or carrying more than 500
# representative genes.  They are opt-in only; the global preprocessing filter
# (length > 10 Mb OR gene count > 500) remains strict for every other species.
LOW_GENE_THRESHOLD_EXCEPTIONS: dict[str, str] = {
    "1433": "Colocasia esculenta; maximum sequence gene count is 83",
    "3127": "Mucuna pruriens; maximum sequence gene count is 35",
    "5616": "Trifolium medium; maximum sequence gene count is 4",
}

# Complete species that are excluded from the WGDI set by design.  Each one is a
# scaffold-level assembly: no nuclear sequence reaches 10 Mb or 500 genes, so
# the filter legitimately keeps nothing.  Numbers measured 2026-12-01 from the
# source annotation (total nuclear genes / longest sequence / most genes on one
# sequence) and repeated here so every run reports the same explicit reason
# instead of a bare "missing".  Removing an entry only makes sense together with
# `--allow-low-gene-exceptions`, which drops both thresholds to zero for it.
BELOW_THRESHOLD_EXCLUSIONS: dict[str, str] = {
    "1433": "Ces; 56238 genes; longest 3.03 Mb; most genes on one sequence 83",
    "6007": "Zma; 20859 genes; longest 2.65 Mb; most genes on one sequence 388",
    "2014": "Fal; 28979 genes; longest 4.72 Mb; most genes on one sequence 374",
    "3127": "Mpr; 63141 genes; longest 0.28 Mb; most genes on one sequence 47",
    "3231": "Nsc; 36369 genes; longest 2.07 Mb; most genes on one sequence 271",
    "4450": "Pal; 52298 genes; longest 2.08 Mb; most genes on one sequence 201",
    "5361": "Sfl; 47481 genes; longest 5.10 Mb; most genes on one sequence 207",
    "5616": "Tme; 119593 genes; longest 0.02 Mb; most genes on one sequence 4",
    "5630": "Tsu; 42704 genes; longest 2.88 Mb; most genes on one sequence 453",
    "5772": "Vsu; 31707 genes; longest 3.66 Mb; most genes on one sequence 402",
}


def read_status_rows() -> list[dict[str, object]]:
    """Read the status table without hard-coding its geometry.

    The header row is located by finding ``show_id``, and every following row
    with a non-empty ``show_id`` is returned.  Adding rows or shifting columns
    in the workbook therefore cannot silently truncate the batch.
    """

    workbook = openpyxl.load_workbook(WORKBOOK, data_only=True)
    try:
        worksheet = (
            workbook[SHEET_NAME]
            if SHEET_NAME in workbook.sheetnames
            else workbook.worksheets[0]
        )
        header_row, headers = _locate_header(worksheet)
        rows: list[dict[str, object]] = []
        for row_index in range(header_row + 1, worksheet.max_row + 1):
            record = {
                name: worksheet.cell(row_index, column).value
                for column, name in headers.items()
            }
            if str(record.get("show_id") or "").strip():
                rows.append(record)
        return rows
    finally:
        workbook.close()


def _locate_header(worksheet) -> tuple[int, dict[int, str]]:
    for row_index in range(1, min(worksheet.max_row, HEADER_SCAN_ROWS) + 1):
        headers = {
            column: str(value).strip()
            for column in range(1, worksheet.max_column + 1)
            if (value := worksheet.cell(row_index, column).value) is not None
            and str(value).strip()
        }
        if any(name.casefold() == "show_id" for name in headers.values()):
            return row_index, headers
    raise RuntimeError(f"no show_id header row found in {WORKBOOK.name}:{SHEET_NAME}")


def read_codes() -> dict[str, str]:
    with NAMES_PATH.open(encoding="utf-8-sig", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        return {
            str(row["show_id"]).strip(): str(row["abbreviation"]).strip()
            for row in reader
            if str(row.get("show_id", "")).strip()
            and str(row.get("abbreviation", "")).strip()
        }


def raw_directories() -> dict[str, Path]:
    return {
        path.name.split("_", 1)[0]: path
        for path in RAW_ROOT.iterdir()
        if path.is_dir() and "_" in path.name
    }


def output_paths(code: str) -> dict[str, Path]:
    directory = OUTPUT_ROOT / code
    return {
        "gff": directory / f"{code}.new.gff",
        "lens": directory / f"{code}.lens",
        "cds": directory / f"{code}.cds",
        "pep": directory / f"{code}.pep",
    }


def _cleanup_tempdir(directory: tempfile.TemporaryDirectory | None) -> None:
    """Remove a staging directory without masking the real per-species result.

    On Windows a still-open handle makes ``cleanup()`` raise ``PermissionError``.
    That must never overwrite the outcome already computed for the species, so
    the failure is retried once and then ignored (the OS reclaims the folder).
    """

    if directory is None:
        return
    for attempt in range(2):
        try:
            directory.cleanup()
            return
        except FileNotFoundError:
            return
        except OSError:
            if attempt == 0:
                time.sleep(0.25)
    shutil.rmtree(directory.name, ignore_errors=True)


def validate_output(code: str) -> dict[str, object] | None:
    paths = output_paths(code)
    if any(not path.is_file() or path.stat().st_size == 0 for path in paths.values()):
        return None
    try:
        return _validate_bundle(
            paths["gff"],
            paths["lens"],
            paths["cds"],
            paths["pep"],
        )
    except (PipelineFailure, OSError, ValueError):
        return None


def _relative_sources(
    species_directory: Path,
    gff: Path,
    cds: Path,
    pep: Path,
) -> tuple[str, str, str]:
    return tuple(
        path.resolve().relative_to(species_directory.resolve()).as_posix()
        for path in (gff, cds, pep)
    )


def _manifest_sources(species_directory: Path) -> tuple[str, str, str] | None:
    for manifest in sorted(species_directory.rglob("*.manifest.tsv")):
        with manifest.open(encoding="utf-8-sig", newline="") as handle:
            rows = list(csv.reader(handle, delimiter="\t"))
        if not rows:
            continue
        header = [field.strip().casefold() for field in rows[0]]
        if "role" in header and "file" in header:
            role_index = header.index("role")
            file_index = header.index("file")
            names_by_role = {
                row[role_index].strip().casefold(): row[file_index].strip()
                for row in rows[1:]
                if len(row) > max(role_index, file_index)
            }
            names = [
                names_by_role.get("gff3", names_by_role.get("gff", "")),
                names_by_role.get("cds", ""),
                names_by_role.get("pep", ""),
            ]
        else:
            values = {
                row[0].strip(): row[1].strip()
                for row in rows
                if len(row) >= 2
                and row[0].strip() in {"file_gff", "file_cds", "file_pep"}
            }
            names = [
                values.get(role, "")
                for role in ("file_gff", "file_cds", "file_pep")
            ]
        paths = [manifest.parent / name for name in names]
        if all(path.is_file() and path.stat().st_size > 0 for path in paths):
            return _relative_sources(species_directory, *paths)
    return None


def _accession_sources(
    species_directory: Path,
    preferred_accession: str,
) -> tuple[str, str, str] | None:
    groups: dict[str, dict[str, list[Path]]] = {}
    for path in species_directory.rglob("*"):
        if not path.is_file() or path.name.lower().endswith(".part"):
            continue
        match = ACCESSION_PREFIX_RE.match(path.name)
        if match is None:
            continue
        lowered = path.name.lower()
        if GFF_RE.search(lowered):
            role = "gff"
        elif CDS_RE.search(lowered) and ("cds" in lowered or "cdna" in lowered):
            role = "cds"
        elif PEP_RE.search(lowered) and re.search(
            r"pep|protein|\.pro\.", lowered
        ):
            role = "pep"
        else:
            continue
        groups.setdefault(match.group(1), {}).setdefault(role, []).append(path)

    complete = {
        accession: roles
        for accession, roles in groups.items()
        if all(roles.get(role) for role in ("gff", "cds", "pep"))
    }
    if not complete:
        return None

    preferred = preferred_accession.strip()
    chosen = next(
        (
            accession
            for accession in complete
            if preferred
            and (
                accession.casefold() == preferred.casefold()
                or accession.casefold() == preferred.split()[0].casefold()
            )
        ),
        None,
    )
    if chosen is None:
        chosen = max(
            complete,
            key=lambda accession: sum(
                path.stat().st_size
                for paths in complete[accession].values()
                for path in paths
            ),
        )
    roles = complete[chosen]
    return _relative_sources(
        species_directory,
        max(roles["gff"], key=lambda path: path.stat().st_size),
        max(roles["cds"], key=lambda path: path.stat().st_size),
        max(roles["pep"], key=lambda path: path.stat().st_size),
    )


def sources_for(
    show_id: str,
    preferred_accession: str = "",
) -> tuple[str, str, str]:
    override = SOURCE_OVERRIDES.get(show_id)
    if override is not None:
        return override
    species_directory = DIRECTORIES[show_id]
    manifest_sources = _manifest_sources(species_directory)
    if manifest_sources is not None:
        return manifest_sources
    accession_sources = _accession_sources(
        species_directory,
        preferred_accession,
    )
    if accession_sources is not None:
        return accession_sources
    bundle = find_bundle_files(species_directory, include_alt=False)
    if bundle is None:
        bundle = find_bundle_files(species_directory, include_alt=True)
    if bundle is not None:
        return _relative_sources(
            species_directory,
            bundle.gff,
            bundle.cds,
            bundle.pep,
        )
    raise KeyError(
        f"show_id={show_id} has no valid output and no audited source override"
    )


def make_species(
    row: dict[str, object],
    sources: tuple[str, str, str],
    genome: str = "",
) -> SpeciesInput:
    show_id = str(row["show_id"])
    species_directory = DIRECTORIES[show_id]
    return SpeciesInput(
        show_id=show_id,
        code=CODES[show_id],
        species=str(row["物种"]),
        order=str(row["目"]),
        family=str(row["科"]),
        directory=species_directory,
        gff_name=sources[0],
        cds_name=sources[1],
        pep_name=sources[2],
        genome_name=genome,
        accession=str(row.get("候选 accession") or "").strip(),
    )


ALTERNATE_DIR_PARTS = {"alt_annotation", "manual_annotation"}


def _iter_species_files(directory: Path):
    """Yield candidate raw files, skipping partial downloads and chunk folders."""

    for path in directory.rglob("*"):
        if not path.is_file() or path.name.lower().endswith(".part"):
            continue
        relative_parts = {
            part.casefold() for part in path.relative_to(directory).parts[:-1]
        }
        if "chunks" in relative_parts:
            continue
        yield path


def _in_alternate_directory(path: Path, directory: Path) -> bool:
    return any(
        part.casefold() in ALTERNATE_DIR_PARTS
        for part in path.relative_to(directory).parts[:-1]
    )


def _accession_bonus(path: Path, preferred_accession: str) -> int:
    preferred = preferred_accession.strip().casefold()
    if not preferred:
        return 0
    name = path.name.casefold()
    if name.startswith(preferred) or name.startswith(preferred.split()[0]):
        return 1
    return 0


def _rank(path: Path, directory: Path, preferred_accession: str) -> tuple[int, int, int]:
    """Preference sort key shared by every candidate scanner (higher is better)."""

    return (
        _accession_bonus(path, preferred_accession),
        0 if _in_alternate_directory(path, directory) else 1,
        path.stat().st_size,
    )


def _gbff_candidates(directory: Path, preferred_accession: str) -> list[Path]:
    """Raw GenBank/GBFF records, best first.

    Every candidate is returned, not just the largest: a GCA submission that
    carries sequence but no CDS annotation must not shadow a smaller sibling
    record that does have coding features.
    """

    candidates = [
        path
        for path in _iter_species_files(directory)
        if GBFF_RE.search(path.name.casefold())
    ]
    return sorted(
        candidates,
        key=lambda path: _rank(path, directory, preferred_accession),
        reverse=True,
    )


def _genome_candidates(directory: Path, preferred_accession: str) -> list[Path]:
    """Genome FASTA candidates, best first, excluding CDS/PEP/RNA files."""

    candidates = [
        path
        for path in _iter_species_files(directory)
        if GENOME_RE.search(path.name.casefold())
        and not CDS_OR_PEP_NAME_RE.search(path.name.casefold())
        and not RNA_NAME_RE.search(path.name.casefold())
    ]
    return sorted(
        candidates,
        key=lambda path: (
            _accession_bonus(path, preferred_accession),
            1 if GENOME_NAME_HINT_RE.search(path.name.casefold()) else 0,
            0 if _in_alternate_directory(path, directory) else 1,
            path.stat().st_size,
        ),
        reverse=True,
    )


def _gff_candidates(directory: Path, preferred_accession: str) -> list[Path]:
    candidates = [
        path
        for path in _iter_species_files(directory)
        if GFF_RE.search(path.name.casefold())
    ]
    return sorted(
        candidates,
        key=lambda path: _rank(path, directory, preferred_accession),
        reverse=True,
    )


def _name_accession(filename: str) -> str:
    match = ACCESSION_PREFIX_RE.match(filename)
    return match.group(1).casefold() if match else ""


def _pair_rank(
    gff: Path,
    genome: Path,
    gff_index: int,
    genome_index: int,
    preferred_accession: str,
) -> tuple[int, int, int, int]:
    """Prefer GFF/genome pairs that describe the same assembly.

    Independent best-first picks can pair a v1 assembly with a v2 annotation.
    Coordinate and seqid checks catch gross mismatches but not a small offset
    within the same seqid, which would splice wrong CDS.
    """

    gff_accession = _name_accession(gff.name)
    genome_accession = _name_accession(genome.name)
    preferred = preferred_accession.strip().casefold()
    same_assembly = bool(gff_accession) and gff_accession == genome_accession
    both_preferred = bool(preferred) and preferred in {
        gff_accession,
        genome_accession,
    } and gff_accession == genome_accession
    same = same_assembly or both_preferred
    return (0 if same else 1, gff_index + genome_index, gff_index, genome_index)


def _gbff_route(
    candidates: list[Path],
    staging: Path,
    code: str,
    failures: list[str],
) -> tuple[tuple[str, str, str], str, str] | None:
    for index, gbff in enumerate(candidates):
        try:
            converted = convert_annotation(
                gbff,
                staging / f"gbff_{index}",
                fmt="gbff",
                prefix=code,
                include_genome=False,
                overwrite=True,
            )
            if not converted.complete:
                raise ConversionError("GBFF conversion was incomplete")
            missing = [
                role
                for role in ("gff", "cds", "pep")
                if role not in converted.outputs
            ]
            if missing:
                raise ConversionError(f"GBFF conversion produced no {missing}")
            return (
                (
                    str(converted.outputs["gff"]),
                    str(converted.outputs["cds"]),
                    str(converted.outputs["pep"]),
                ),
                "",
                f"gbff:{gbff.name}",
            )
        except (ConversionError, RuntimeError) as error:
            # GCA GenBank submissions frequently carry sequence only, with no
            # CDS annotations.  Try the next record instead of giving up.
            failures.append(f"GBFF {gbff.name}: {error}")
    return None


def _genome_gff_route(
    gffs: list[Path],
    genomes: list[Path],
    staging: Path,
    code: str,
    preferred_accession: str,
    failures: list[str],
) -> tuple[tuple[str, str, str], str, str] | None:
    usable: list[Path] = []
    for gff in gffs:
        try:
            detected_format = detect_gff_format(gff).format
        except GffFormatError as error:
            failures.append(f"genome+GFF route: {gff.name}: {error}")
            continue
        if detected_format not in CDS_BEARING_FORMATS:
            failures.append(
                f"genome+GFF route: {gff.name} is a {detected_format} GFF with no "
                "CDS rows; genome+GFF extraction needs CDS features"
            )
            continue
        usable.append(gff)
    if not usable:
        return None

    pairs = sorted(
        (
            (_pair_rank(gff, genome, gi, ni, preferred_accession), gff, genome)
            for gi, gff in enumerate(usable)
            for ni, genome in enumerate(genomes)
        ),
        key=lambda item: item[0],
    )
    for attempt, (_rank_value, gff, genome) in enumerate(pairs[:MAX_DERIVE_ATTEMPTS]):
        cds_output = staging / f"{code}.derive.{attempt}.cds.fa"
        pep_output = staging / f"{code}.derive.{attempt}.pep.fa"
        try:
            extract_cds_pep_from_gff(genome, gff, cds_output, pep_output)
            return (
                (str(gff), str(cds_output), str(pep_output)),
                str(genome),
                f"genome+gff:{genome.name}+{gff.name}",
            )
        except (SequenceExtractionError, OSError, ValueError) as error:
            failures.append(f"genome+GFF route: {genome.name} + {gff.name}: {error}")
            for leftover in (cds_output, pep_output):
                if leftover.exists():
                    leftover.unlink(missing_ok=True)
    return None


def derived_sources(
    row: dict[str, object],
    code: str,
    staging: Path,
) -> tuple[tuple[str, str, str], str, str]:
    """Build a runnable source triplet from GBFF or genome+GFF raw inputs.

    Returns ``((gff, cds, pep), genome, route_label)``.  Raises ``KeyError``
    when the species folder offers neither route, so the caller can report the
    species as pending instead of crashing the batch.
    """

    show_id = str(row["show_id"])
    directory = DIRECTORIES[show_id]
    accession = str(row.get("候选 accession") or "").strip()
    failures: list[str] = []

    gbff_candidates = _gbff_candidates(directory, accession)
    gff_candidates = _gff_candidates(directory, accession)
    genome_candidates = _genome_candidates(directory, accession)

    # Route A: one GBFF record already contains genome, CDS and translations.
    # The converter writes region rows carrying the true LOCUS length, so lens
    # accuracy does not depend on a separate genome FASTA extraction.
    derived = _gbff_route(gbff_candidates, staging, code, failures)
    if derived is not None:
        return derived

    # Route B: genome FASTA plus a coding GFF; splice and translate CDS/PEP.
    derived = _genome_gff_route(
        gff_candidates,
        genome_candidates,
        staging,
        code,
        accession,
        failures,
    )
    if derived is not None:
        return derived

    detail = [
        f"{label}={len(items)}"
        for label, items in (
            ("GBFF", gbff_candidates),
            ("GFF", gff_candidates),
            ("genome", genome_candidates),
        )
        if items
    ]
    reason = (
        "no derivable source"
        if failures
        else "no GBFF record and no genome FASTA + coding GFF pair"
    )
    raise KeyError(
        f"show_id={show_id} has {reason}"
        + (f" (candidates: {', '.join(detail)})" if detail else "")
        + ("; " + " | ".join(failures) if failures else "")
    )
    raise KeyError(
        f"show_id={show_id} has {reason}"
        + (f" (inputs seen: {', '.join(detail)})" if detail else "")
        + ("; " + " | ".join(failures) if failures else "")
    )


def main() -> int:
    parser = argparse.ArgumentParser(
        description="Preprocess every complete species into four WGDI files."
    )
    parser.add_argument(
        "--species",
        default="",
        help="Optional comma-separated show IDs for a pilot or subset.",
    )
    parser.add_argument(
        "--process",
        action="store_true",
        help="Generate missing outputs. Without this flag, only audit.",
    )
    parser.add_argument(
        "--rerun-all",
        action="store_true",
        help=(
            "Regenerate every selected complete species, replacing any existing "
            "four-file bundle."
        ),
    )
    parser.add_argument(
        "--allow-low-gene-exceptions",
        action="store_true",
        help=(
            "For explicitly listed complete species whose assemblies have no "
            "sequence longer than 10 Mb or above 500 genes, generate a temporary "
            "four-file bundle with the sequence-count cap still applied."
        ),
    )
    parser.add_argument(
        "--min-genes-per-sequence",
        type=int,
        default=500,
        help="Keep a sequence when its representative gene count exceeds this.",
    )
    parser.add_argument(
        "--min-length-bp-per-sequence",
        type=int,
        default=10_000_000,
        help="Keep a sequence when its length in bp exceeds this (OR with genes).",
    )
    parser.add_argument(
        "--target-coverage",
        type=float,
        default=0.90,
        help=(
            "Gene-retention bar for wgdi_ready=yes; a bundle below this is "
            "reported as marginal."
        ),
    )
    parser.add_argument(
        "--min-retention",
        type=float,
        default=0.5,
        help=(
            "Reject a freshly generated bundle whose retained gene fraction is "
            "below this value (0 disables the gate). Species covered by "
            "--allow-low-gene-exceptions are exempt."
        ),
    )
    parser.add_argument(
        "--max-sequences",
        type=int,
        default=200,
        help=(
            "Cap on sequences per species. Applies to every species, including "
            "the low-gene exceptions; truncation is reported in the summary."
        ),
    )
    args = parser.parse_args()

    selected = {
        item.strip()
        for item in args.species.split(",")
        if item.strip()
    }
    rows = [
        row
        for row in read_status_rows()
        if row["当前状态"] == "complete"
        and (not selected or str(row["show_id"]) in selected)
    ]
    missing_codes = sorted(
        str(row["show_id"])
        for row in rows
        if not CODES.get(str(row["show_id"]))
        or not DIRECTORIES.get(str(row["show_id"]))
    )
    if missing_codes:
        raise RuntimeError(f"abbreviation or raw directory missing: {missing_codes}")

    valid_existing: list[dict[str, object]] = []
    pending: list[dict[str, object]] = []
    invalid_existing: list[str] = []
    replaced_existing: list[str] = []
    truncated: list[dict[str, object]] = []
    threshold_exceptions: list[dict[str, object]] = []
    for row in rows:
        code = CODES[str(row["show_id"])]
        existing = validate_output(code)
        output_present = (OUTPUT_ROOT / code).exists()
        if existing is not None and not args.rerun_all:
            valid_existing.append(
                {
                    "show_id": str(row["show_id"]),
                    "code": code,
                    "species": row["物种"],
                    **existing,
                }
            )
            continue
        if output_present:
            # --rerun-all replaces a *valid* bundle on purpose; only a genuinely
            # broken one belongs in invalid_existing.
            (replaced_existing if existing is not None else invalid_existing).append(code)
        if not args.process:
            entry = {
                "show_id": str(row["show_id"]),
                "code": code,
                "species": row["物种"],
            }
            note = BELOW_THRESHOLD_EXCLUSIONS.get(str(row["show_id"]))
            if note is not None:
                entry["excluded_by_design"] = note
            pending.append(entry)
            continue
        try:
            sources = sources_for(
                str(row["show_id"]),
                str(row.get("候选 accession") or ""),
            )
            genome_source = ""
            source_route = "existing_bundle"
        except KeyError:
            sources = None
            genome_source = ""
            source_route = ""
        temporary_derived = None
        try:
            if str(row["show_id"]) in GTF_SOURCES:
                gtf_sources = GTF_SOURCES[str(row["show_id"])]
                species_directory = DIRECTORIES[str(row["show_id"])]
                temporary_derived = tempfile.TemporaryDirectory(
                    prefix=f"_gtf_{code}_",
                    dir=LAB_ROOT / "03_code",
                )
                try:
                    converted = convert_annotation(
                        species_directory / gtf_sources[0],
                        Path(temporary_derived.name),
                        fmt="gtf",
                        prefix=code,
                        include_genome=False,
                        overwrite=True,
                    )
                    if not converted.complete or "gff" not in converted.outputs:
                        raise ConversionError("GTF conversion did not produce a GFF")
                except (ConversionError, RuntimeError, OSError) as error:
                    # A broken GTF must not abort the whole batch.
                    pending.append(
                        {
                            "show_id": str(row["show_id"]),
                            "code": code,
                            "species": row["物种"],
                            "error": f"gtf_conversion: {error}",
                        }
                    )
                    print(
                        f"[DERIVE-FAIL] {code} show_id={row['show_id']} "
                        f"error=gtf_conversion: {error}",
                        flush=True,
                    )
                    continue
                sources = (
                    str(converted.outputs["gff"]),
                    gtf_sources[1],
                    gtf_sources[2],
                )
                source_route = f"gtf:{gtf_sources[0]}"
            elif sources is None:
                # No GFF/CDS/PEP triplet: derive one from a GBFF record or
                # from a genome FASTA plus a coding GFF.  A raw file that cannot
                # be converted is reported as pending, never as a batch crash.
                temporary_derived = tempfile.TemporaryDirectory(
                    prefix=f"_derive_{code}_",
                    dir=LAB_ROOT / "03_code",
                )
                try:
                    sources, genome_source, source_route = derived_sources(
                        row,
                        code,
                        Path(temporary_derived.name),
                    )
                except (
                    KeyError,
                    ConversionError,
                    SequenceExtractionError,
                    RuntimeError,
                ) as error:
                    pending.append(
                        {
                            "show_id": str(row["show_id"]),
                            "code": code,
                            "species": row["物种"],
                            "error": str(error),
                        }
                    )
                    print(
                        f"[DERIVE-FAIL] {code} show_id={row['show_id']} "
                        f"error={error}",
                        flush=True,
                    )
                    continue
            species = make_species(row, sources, genome_source)
            use_low_gene_exception = (
                args.allow_low_gene_exceptions
                and str(row["show_id"]) in LOW_GENE_THRESHOLD_EXCEPTIONS
            )
            minimum_genes = 0 if use_low_gene_exception else args.min_genes_per_sequence
            minimum_length_bp = (
                0 if use_low_gene_exception else args.min_length_bp_per_sequence
            )
            if use_low_gene_exception:
                threshold_exceptions.append(
                    {
                        "show_id": str(row["show_id"]),
                        "code": code,
                        "reason": LOW_GENE_THRESHOLD_EXCEPTIONS[
                            str(row["show_id"])
                        ],
                    }
                )
            options = PipelineOptions(
                project_root=LAB_ROOT,
                analysis_dirname="02_processed_data",
                write_reports=False,
                accession_policy="legacy",
                format_exceptions=load_format_exceptions(PIPELINE_ROOT),
                min_genes_per_sequence=minimum_genes,
                min_length_bp_per_sequence=minimum_length_bp,
                target_gene_coverage=args.target_coverage,
                max_sequences=args.max_sequences,
                # The decision to write was already made above: a valid bundle
                # was skipped, so anything reaching here is missing or broken
                # and must be rebuilt.  Leaving this tied to --rerun-all made
                # "repair structurally invalid bundles" impossible.
                overwrite=True,
                species_names_path=NAMES_PATH,
            )
            print(
                f"[START] {code} show_id={species.show_id} {species.species} "
                f"route={source_route} gff={species.gff_name} "
                f"cds={species.cds_name} pep={species.pep_name}"
                + (f" genome={species.genome_name}" if species.genome_name else ""),
                flush=True,
            )
            result = process_species(species, options)
            ratio = result.get("retain_ratio")
            if result.get("truncated"):
                truncated.append(
                    {
                        "show_id": species.show_id,
                        "code": code,
                        "eligible_sequences": result.get("eligible_sequences"),
                        "kept_sequences": result.get("kept_sequences"),
                        "max_sequences": options.max_sequences,
                    }
                )
                print(
                    f"[TRUNCATED] {code} eligible="
                    f"{result.get('eligible_sequences')} kept="
                    f"{result.get('kept_sequences')} cap={options.max_sequences}",
                    flush=True,
                )
            retention_floor = 0.0 if use_low_gene_exception else args.min_retention
            validation = (
                validate_output(code)
                if result.get("status") == "OK"
                else None
            )
            if (
                validation is not None
                and retention_floor
                and isinstance(ratio, (int, float))
                and ratio < retention_floor
            ):
                # Retaining fewer genes than the floor means the WGDI set is not
                # a faithful view of the annotation.  The bundle is kept on disk
                # (regenerating large genomes is expensive) but it is reported as
                # pending, so it is never counted as an accepted result.
                pending.append(
                    {
                        "show_id": species.show_id,
                        "code": code,
                        "species": species.species,
                        "source_route": source_route,
                        "error": (
                            f"low_gene_retention: ratio={ratio} < "
                            f"min_retention={retention_floor}; bundle written but "
                            "not accepted"
                        ),
                        "retain_ratio": ratio,
                        "wgdi_ready": result.get("wgdi_ready"),
                        "n_wgdi_genes": result.get("n_wgdi_genes"),
                        "n_wgdi_sequences": result.get("n_wgdi_sequences"),
                    }
                )
                print(
                    f"[LOW-RETENTION] {code} ratio={ratio} "
                    f"floor={retention_floor} -> not accepted",
                    flush=True,
                )
                continue
        except (
            ConversionError,
            SequenceExtractionError,
            GffFormatError,
            PipelineFailure,
            OSError,
            RuntimeError,
            ValueError,
        ) as error:
            # process_species already turns PipelineFailure into a FAIL result,
            # so reaching here means an unexpected per-species problem.  Record
            # it and keep the batch running instead of aborting 149 species.
            pending.append(
                {
                    "show_id": str(row["show_id"]),
                    "code": code,
                    "species": row["物种"],
                    "error": f"{type(error).__name__}: {error}",
                }
            )
            print(
                f"[ERROR] {code} show_id={row['show_id']} "
                f"{type(error).__name__}: {error}",
                flush=True,
            )
            continue
        finally:
            _cleanup_tempdir(temporary_derived)
        if validation is None:
            pending.append(
                {
                    "show_id": species.show_id,
                    "code": code,
                    "species": species.species,
                    "source_route": source_route,
                    **result,
                }
            )
            note = BELOW_THRESHOLD_EXCLUSIONS.get(str(row["show_id"]))
            if note is not None:
                pending[-1]["excluded_by_design"] = note
                print(
                    f"[BELOW-THRESHOLD] {code} excluded by design: {note}",
                    flush=True,
                )
        else:
            valid_existing.append(
                {
                    "show_id": species.show_id,
                    "code": code,
                    "species": species.species,
                    "source_route": source_route,
                    **validation,
                }
            )
        print(
            f"[{result.get('status')}] {code} show_id={species.show_id} "
            f"genes={result.get('n_wgdi_genes', '')} "
            f"seqs={result.get('n_wgdi_sequences', '')} "
            f"reason={result.get('reason', '')}",
            flush=True,
        )

    summary = {
        "complete_selected": len(rows),
        "valid_after_run": len(valid_existing),
        "not_done": len(pending),
        "invalid_existing": invalid_existing,
        "replaced_existing": replaced_existing,
        "truncated": truncated,
        "threshold_exceptions": threshold_exceptions,
        "excluded_by_design": sum(
            1
            for entry in pending
            if entry.get("excluded_by_design") is not None
        ),
        "min_retention": args.min_retention,
        "target_coverage": args.target_coverage,
        "pending": pending,
    }
    print(json.dumps(summary, ensure_ascii=False, indent=2))
    # Species excluded by the documented threshold decision are expected, not a
    # batch failure.  Only an unexpected pending entry makes the run non-zero.
    unexpected = [
        entry for entry in pending if entry.get("excluded_by_design") is None
    ]
    return 0 if not unexpected else 1


CODES = read_codes()
DIRECTORIES = raw_directories()


if __name__ == "__main__":
    raise SystemExit(main())
