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

def _find_lab_root(start: Path) -> Path:
    """Locate the lab root by its data markers, not by how deep this file sits.

    Counting ``parent`` levels breaks the moment the tree is reorganised, so the
    root is identified by what it contains.
    """

    for candidate in (start, *start.parents):
        if (candidate / "01_data").is_dir() and (candidate / "02_processed_data").is_dir():
            return candidate
    raise RuntimeError(
        f"cannot locate the lab root above {start}: expected 01_data and "
        "02_processed_data to exist in the same directory"
    )


def _find_pipeline_code_root(start: Path) -> Path:
    """Locate ``pgci_preprocess``'s import root wherever the pipeline lives."""

    for base in (start, *start.parents):
        for candidate in (
            base / "pipeline" / "code",
            base / "code" / "pipeline" / "code",
            base / "code",
            base,
        ):
            if (candidate / "src" / "pgci_preprocess").is_dir():
                return candidate
    raise RuntimeError(f"cannot locate the pgci_preprocess package above {start}")


#: 本文件所在包上两级 = code/ 根（不论它在目录树里嵌多深）。
CODE_ROOT = Path(__file__).resolve().parents[2]
#: 实验根：优先向上自动探测；探测不到时等 --lab-root 显式指定（skill 安装位置）。
LAB_ROOT: Path | None = None
RAW_ROOT: Path | None = None
OUTPUT_ROOT: Path | None = None
WORKBOOK: Path | None = None
#: 派生用的临时暂存区。**必须在代码目录之外**：代码目录只放代码，产物统一落到
#: 01/02/04/05/06 这些数据目录下。启动时会清理 6 小时前的残留。
WORK_ROOT: Path | None = None


def _require(value: Path | None, label: str) -> Path:
    if value is None:
        raise RuntimeError(f"{label} is not configured; pass --lab-root explicitly")
    return value


def _default_workbook(lab: Path) -> Path:
    for pattern in ("species*list*.xlsx", "species*.xlsx"):
        matches = sorted(lab.glob(pattern))
        if matches:
            return matches[0]
    return lab / "species_list.xlsx"


def _configure_roots(
    lab: Path,
    workbook: Path | None = None,
    sheet: str | None = None,
) -> None:
    global LAB_ROOT, RAW_ROOT, OUTPUT_ROOT, WORKBOOK, WORK_ROOT, SHEET_NAME
    LAB_ROOT = lab
    RAW_ROOT = lab / "01_data"
    OUTPUT_ROOT = lab / "02_processed_data"
    WORKBOOK = workbook if workbook is not None else _default_workbook(lab)
    WORK_ROOT = lab / "06_reports" / "work" / "derive_staging"
    if sheet is not None:
        SHEET_NAME = sheet


try:
    _configure_roots(_find_lab_root(CODE_ROOT))
except RuntimeError:
    pass
SHEET_NAME: str | None = None
# How far to scan for the ``show_id`` header row before giving up.
HEADER_SCAN_ROWS = 30
# Upper bound on GFF/genome pairings tried per species during derivation.
MAX_DERIVE_ATTEMPTS = 6
# How many candidate GFFs have their structure probed (detection reads the file).
MAX_GFF_FORMAT_PROBES = 6
# Which backend derives CDS/PEP from genome + GFF.
#   auto    - built-in extractor first, gffread only if it fails (default)
#   python  - built-in extractor only
#   gffread - gffread only (opt-in; still ORF-gated before use)
EXTRACT_BACKENDS = ("auto", "python", "gffread")
PIPELINE_ROOT = _find_pipeline_code_root(CODE_ROOT)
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
    write_backfill_qc,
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
from pgci_preprocess.fasta import open_text  # noqa: E402
from pgci_preprocess.species_names import load_species_names  # noqa: E402
from pgci_preprocess.sequence_extract import (  # noqa: E402
    SequenceExtractionError,
    extract_cds_pep_from_gff,
)
from pgci_preprocess import gffread_extract  # noqa: E402
from pgci_preprocess.misnamed import scan as scan_misnamed  # noqa: E402


ACCESSION_PREFIX_RE = re.compile(
    r"^((?:GC[AF]_\d+\.\d+|GWH[A-Z0-9]+(?:\.\d+)?))",
    re.IGNORECASE,
)

# Raw GenBank/GenBank-flat-file records carry genome, CDS and protein in one file.
# A trailing ".txt" is tolerated: publisher downloads append it to supplementary
# files, and the suffix must never hide real data from discovery.
GBFF_RE = re.compile(
    r"\.(?:gbff|gbk|gb|genbank)(?:\.(?:gz|bz2|xz|zip))?(?:\.txt)?$",
    re.IGNORECASE,
)
# Genome FASTA suffixes.  CDS/PEP-like names are filtered out separately.
GENOME_RE = re.compile(
    r"\.(?:fna|fa|fasta|fas|fa\.dna)(?:\.(?:gz|bz2|xz|zip))?(?:\.txt)?$",
    re.IGNORECASE,
)
CDS_OR_PEP_NAME_RE = re.compile(
    r"(?:^|[._-])(?:cds|cdna|protein|pep|pro|faa)(?:[._-]|$)"
)
# NCBI ships ``*_rna_from_genomic.fna.gz`` beside the genome.  It is nucleotide
# FASTA but carries RNA records, so it must never be treated as the assembly.
# Boundary anchors keep species names such as ``Alternanthera`` from matching.
RNA_NAME_RE = re.compile(
    r"(?:^|[._-])(?:rna|ncrna|trna|rrna|mrna)(?:[._-]|$)|rna_from_genomic"
)
GENOME_NAME_HINT_RE = re.compile(r"genome|genomic|assembly|chromosome|scaffold|\btop")
# Repeat / transposon annotations also contain gene- and CDS-like rows, so a
# structural check alone cannot tell them apart from a coding annotation.  They
# are usually far larger than the coding GFF, which means size ranking would
# pick them.  These name signals demote them instead.
REPEAT_ANNOTATION_RE = re.compile(
    r"repeat|transposon|helitron|masked|rmsk|rm\.out|(?:^|[._-])te(?:[._-]|$)"
)
CODING_ANNOTATION_HINT_RE = re.compile(r"genomic|annotation|protein|coding|genes?")
# GFF structures that actually carry CDS rows; genome-based derivation needs one.
CDS_BEARING_FORMATS = {"standard", "transcript_only", "gene_cds_direct"}


# Species whose published CDS/PEP files cannot be paired with their GFF because
# the two use different identifier levels (gene-level FASTA heads vs transcript
# level GFF parents).  They must be derived from genome + GFF instead of reusing
# the bundle; the identifier check alone would wrongly accept the pairing.
FORCE_DERIVE: set[str] = {"2718"}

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
    # 2718 Lemna minuta: alt_annotation/ 已于 2026-12-03 删除（注释质量不合格），
    # 现存 associated_files/lmin_files/ 的 CDS/PEP 是基因级 ID，而 GFF 的父级是
    # 转录本级 ID（LmChr1.g1 vs LmChr1.g1.t1），两者不相交，只能现场派生。
    # 见下方 FORCE_DERIVE。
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
        "associated_files/Genemodel_Sflavescens.gff3",
        "Sophora_flavescens.cds.fa",
        "Sophora_flavescens.pep.fa",
    ),
    "5364": (
        "associated_files/Genemodel_Skoreensis.gff3",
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
        "Vicia_sativa.gff3",
        "Vicia_sativa.cds.fa",
        "Vicia_sativa.pep.fa",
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
    "5361": "Sfl; 51461 genes; longest 5.10 Mb; most genes on one sequence 207",
    "5616": "Tme; 119593 genes; longest 0.02 Mb; most genes on one sequence 4",
    "5630": "Tsu; 42704 genes; longest 2.88 Mb; most genes on one sequence 453",
    "5772": "Vsu; 31707 genes; longest 3.66 Mb; most genes on one sequence 402",
}


def _normalize_show_id(value: object) -> str:
    """Return a bare numeric show_id for int/float/str cell values.

    ``openpyxl`` returns integers for normal cells, but a column formatted as
    number can yield ``1033.0``; that must not silently drop the species.
    """

    if value is None:
        return ""
    if isinstance(value, float) and value.is_integer():
        return str(int(value))
    text = str(value).strip()
    if text.endswith(".0") and text[:-2].isdigit():
        return text[:-2]
    return text


def read_status_rows() -> list[dict[str, object]]:
    """Read the status table without hard-coding its geometry.

    The header row is located by finding ``show_id``, and every following row
    with a non-empty ``show_id`` is returned.  Adding rows or shifting columns
    in the workbook therefore cannot silently truncate the batch.
    """

    try:
        import openpyxl
    except ImportError as exc:
        raise RuntimeError(
            "openpyxl is required to read Excel workbooks in prepare-batch; "
            "install it with `pip install openpyxl`."
        ) from exc

    workbook_path = _require(WORKBOOK, "WORKBOOK")
    workbook = openpyxl.load_workbook(workbook_path, data_only=True)
    try:
        worksheet = None
        header_row = 0
        headers: dict[int, str] = {}
        if SHEET_NAME and SHEET_NAME in workbook.sheetnames:
            worksheet = workbook[SHEET_NAME]
            header_row, headers = _locate_header(worksheet, workbook_path)
        else:
            if SHEET_NAME:
                print(
                    f"[WARN] sheet {SHEET_NAME!r} not found in {workbook_path.name}; "
                    "scanning sheets for show_id header",
                    flush=True,
                )
            for candidate in workbook.worksheets:
                try:
                    header_row, headers = _locate_header(candidate, workbook_path)
                except RuntimeError:
                    continue
                worksheet = candidate
                break
            if worksheet is None:
                worksheet = workbook.worksheets[0]
                header_row, headers = _locate_header(worksheet, workbook_path)
        rows: list[dict[str, object]] = []
        for row_index in range(header_row + 1, worksheet.max_row + 1):
            record = {
                name: worksheet.cell(row_index, column).value
                for column, name in headers.items()
            }
            # Only numeric ids are species.  The sheet also carries a summary
            # block below the table whose labels sit in the same column, and an
            # id must never be a label like "合计".
            show_id = _normalize_show_id(record.get("show_id"))
            if show_id.isdigit():
                record["show_id"] = show_id
                rows.append(record)
        return rows
    finally:
        workbook.close()


def _locate_header(worksheet, workbook_path: Path | None = None) -> tuple[int, dict[int, str]]:
    for row_index in range(1, min(worksheet.max_row, HEADER_SCAN_ROWS) + 1):
        headers = {
            column: str(value).strip()
            for column in range(1, worksheet.max_column + 1)
            if (value := worksheet.cell(row_index, column).value) is not None
            and str(value).strip()
        }
        if any(name.casefold() == "show_id" for name in headers.values()):
            return row_index, headers
    wb_name = workbook_path.name if workbook_path is not None else "<workbook>"
    raise RuntimeError(f"no show_id header row found in {wb_name}:{worksheet.title}")


def read_codes() -> dict[str, str]:
    """show_id -> 物种缩写，直接复用包内的权威解析（含冲突/重复校验）。"""

    names = load_species_names(PIPELINE_ROOT, explicit_path=NAMES_PATH)
    if names is None:
        raise RuntimeError(f"species abbreviation table not found: {NAMES_PATH}")
    return {show_id: entry.abbreviation for show_id, entry in names.by_show_id.items()}


def raw_directories() -> dict[str, Path]:
    raw_root = _require(RAW_ROOT, "RAW_ROOT")
    return {
        path.name.split("_", 1)[0]: path
        for path in raw_root.iterdir()
        if path.is_dir() and "_" in path.name
    }


def read_order_latin() -> dict[str, str]:
    """物种缩写 -> 拉丁目，取自权威缩写表。"""

    names = load_species_names(PIPELINE_ROOT, explicit_path=NAMES_PATH)
    if names is None:
        return {}
    return {
        entry.abbreviation: entry.order
        for entry in names.by_code.values()
        if entry.order
    }


ORDER_LATIN_BY_CODE = read_order_latin()
#: 物种缩写 -> 中文目。处理某个物种时由总表登记；审计阶段回落到磁盘上的目目录。
ORDER_CN_BY_CODE: dict[str, str] = {}


def register_order(code: str, order_cn: str) -> None:
    """记下物种所属的中文目，供输出目录命名使用。"""

    if code and order_cn:
        ORDER_CN_BY_CODE[code] = order_cn


def _order_cn_from_disk() -> dict[str, str]:
    """拉丁目 -> 中文目，从 ``02_processed_data`` 下已有的 ``<中文>_<拉丁>`` 反推。"""

    mapping: dict[str, str] = {}
    output_root = _require(OUTPUT_ROOT, "OUTPUT_ROOT")
    if not output_root.is_dir():
        return mapping
    for entry in output_root.iterdir():
        if not entry.is_dir() or "_" not in entry.name:
            continue
        chinese, _, latin = entry.name.partition("_")
        if chinese and latin:
            mapping.setdefault(latin, chinese)
    return mapping


_SPECIES_DIR_INDEX: dict[str, Path] | None = None


def _species_dir_index() -> dict[str, Path]:
    """缩写 -> 已存在的四件套目录；目级布局与旧的扁平布局都认。"""

    global _SPECIES_DIR_INDEX
    if _SPECIES_DIR_INDEX is not None:
        return _SPECIES_DIR_INDEX
    index: dict[str, Path] = {}
    output_root = _require(OUTPUT_ROOT, "OUTPUT_ROOT")
    if output_root.is_dir():
        for entry in output_root.iterdir():
            if not entry.is_dir():
                continue
            if "_" in entry.name:
                for child in entry.iterdir():
                    if child.is_dir():
                        index.setdefault(child.name, child)
            else:
                index.setdefault(entry.name, entry)
    _SPECIES_DIR_INDEX = index
    return index


def order_dir_name(code: str) -> str:
    """物种所属目目录名：``<中文目>_<拉丁目>``，解析不出时退化为能拿到的部分。"""

    latin = ORDER_LATIN_BY_CODE.get(code, "")
    chinese = ORDER_CN_BY_CODE.get(code) or _order_cn_from_disk().get(latin, "")
    if chinese and latin:
        return f"{chinese}_{latin}"
    return chinese or latin


def species_output_dir(code: str) -> Path:
    """四件套目录：已存在就沿用（兼容扁平旧布局），否则按目目录新建。"""

    index = _species_dir_index()
    existing = index.get(code)
    if existing is not None:
        return existing
    group = order_dir_name(code)
    output_root = _require(OUTPUT_ROOT, "OUTPUT_ROOT")
    target = output_root / group / code if group else output_root / code
    index[code] = target
    return target


def output_paths(code: str) -> dict[str, Path]:
    directory = species_output_dir(code)
    return {
        "gff": directory / f"{code}.new.gff",
        "lens": directory / f"{code}.lens",
        "cds": directory / f"{code}.cds",
        "pep": directory / f"{code}.pep",
    }


#: Written when a bundle is produced but rejected by the retention gate.  The
#: files stay on disk (regenerating a genome is expensive), but the next run
#: must not mistake them for an accepted result.
LOW_RETENTION_MARKER = ".low_retention"


def qc_path(code: str) -> Path:
    return species_output_dir(code) / f"{code}.qc.json"


def ensure_qc(
    code: str,
    validation: dict[str, object],
    *,
    show_id: str = "",
    species: str = "",
) -> bool:
    """Backfill a minimal QC record for a pre-existing four-piece bundle.

    Returns ``True`` when a new record was written.  Existing QC is never
    overwritten; a full run replaces a backfilled record with measured values.
    """

    if qc_path(code).is_file():
        return False
    write_backfill_qc(
        species_output_dir(code),
        code,
        validation,
        show_id=show_id,
        species=species,
    )
    return True


def _staging_parent() -> Path:
    """Directory that holds per-species derivation staging."""

    root = _require(WORK_ROOT, "WORK_ROOT")
    root.mkdir(parents=True, exist_ok=True)
    return root


def _sweep_stale_staging(max_age_hours: float = 6.0) -> list[str]:
    """Remove derivation staging left behind by a killed process.

    ``finally`` cannot run when the interpreter is killed, and one staged genome
    can be gigabytes, so stale directories are swept at startup.
    """

    removed: list[str] = []
    root = _require(WORK_ROOT, "WORK_ROOT")
    if not root.is_dir():
        return removed
    cutoff = time.time() - max_age_hours * 3600
    for path in root.iterdir():
        if not path.is_dir():
            continue
        if not (path.name.startswith("_derive_") or path.name.startswith("_gtf_")):
            continue
        try:
            if path.stat().st_mtime > cutoff:
                continue
        except OSError:
            continue
        shutil.rmtree(path, ignore_errors=True)
        removed.append(path.name)
    return removed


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
    directory = species_output_dir(code)
    if (directory / LOW_RETENTION_MARKER).is_file():
        # A previous run wrote the bundle but rejected it on retention; do not
        # let a structure-only check promote it to "valid" on the next run.
        return None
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
    base = species_directory.resolve()
    return (
        gff.resolve().relative_to(base).as_posix(),
        cds.resolve().relative_to(base).as_posix(),
        pep.resolve().relative_to(base).as_posix(),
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


def _sources_exist(directory: Path, names: tuple[str, str, str]) -> bool:
    return all(
        (directory / name).is_file() and (directory / name).stat().st_size > 0
        for name in names
    )


def _sample_fasta_keys(path: Path, limit: int = 3000) -> set[str]:
    keys: set[str] = set()
    try:
        with open_text(path) as handle:
            for line in handle:
                if line.startswith(">"):
                    parts = line[1:].split()
                    if parts:
                        keys.add(parts[0])
                    if len(keys) >= limit:
                        break
    except OSError:
        return set()
    return keys


def _strip_id_prefix(value: str) -> str:
    """Drop the namespace prefixes GFF3/sequence databases put in front of IDs."""

    text = value.strip().strip('"')
    for prefix in ("gene:", "transcript:", "mRNA:", "rna-", "gene-", "cds-", "exon-"):
        if text.startswith(prefix):
            return text[len(prefix) :]
    return text


def _sample_gff_ids(path: Path, limit: int = 3000) -> set[str]:
    """Collect gene and transcript identifiers from the head of a GFF/GTF file.

    Only gene/transcript-level features are sampled: exon, UTR and CDS children
    carry their own ids (``cds.X.1``, ``3utr.X.1``) that never appear as FASTA
    keys, and including them would drown the identifiers we care about.
    """

    ids: set[str] = set()
    wanted = {"gene", "mRNA", "transcript", "pseudogene", "ncRNA", "tRNA", "rRNA"}
    try:
        with open_text(path) as handle:
            for line in handle:
                if line.startswith("#") or not line.strip():
                    continue
                fields = line.rstrip("\r\n").split("\t")
                if len(fields) == 9:
                    if fields[2] not in wanted:
                        continue
                    for item in fields[8].split(";"):
                        key, _, value = item.partition("=")
                        if key.strip() in {"ID", "Parent", "Name", "transcript_id"}:
                            for part in value.split(","):
                                cleaned = _strip_id_prefix(part)
                                if cleaned:
                                    ids.add(cleaned)
                elif len(fields) >= 5:
                    # five-column simplified GFF: the id is the last column
                    cleaned = _strip_id_prefix(fields[-1])
                    if cleaned:
                        ids.add(cleaned)
                if len(ids) >= limit:
                    break
    except OSError:
        return set()
    return ids


def _triplet_consistent(directory: Path, names: tuple[str, str, str]) -> bool:
    """Do the GFF identifiers appear in the CDS keys, and CDS agree with PEP?

    Nothing is hard-coded: a species folder may hold several annotations, and the
    usable pairing is the one whose identifiers actually agree.  An override or a
    lost pairing therefore degrades to discovery instead of producing a bundle
    that silently rejects every gene.
    """

    if not _sources_exist(directory, names):
        return False
    gff_ids = _sample_gff_ids(directory / names[0])
    cds_keys = _sample_fasta_keys(directory / names[1])
    pep_keys = _sample_fasta_keys(directory / names[2])
    if not gff_ids or not cds_keys:
        # An empty sample means the identifier check could not be performed at
        # all.  Accepting it would let a mismatched GFF/CDS/PEP trio through and
        # reject every gene later, so fail closed and try the next candidate.
        return False
    return bool(gff_ids & cds_keys) and bool(cds_keys & pep_keys)


def _ranked_triplets(
    directory: Path,
    preferred_accession: str = "",
    limit: int = 4,
) -> list[tuple[str, str, str]]:
    """Plausible GFF/CDS/PEP pairings, best first.

    Pairing is not decided by size alone: the caller checks identifier agreement,
    so a publisher protein file sitting beside a derived one cannot win merely by
    being larger.
    """

    gffs = _gff_candidates(directory, preferred_accession)[:limit]
    if not gffs:
        return []

    def collect(role: str) -> list[Path]:
        found: list[Path] = []
        for path in _iter_species_files(directory):
            name = path.name.casefold()
            if role == "cds":
                if not CDS_RE.search(name) or "cds" not in name and "cdna" not in name:
                    continue
            else:
                if not PEP_RE.search(name) or not (
                    "pep" in name or "protein" in name or ".pro." in name
                ):
                    continue
            found.append(path)
        return sorted(
            found,
            key=lambda path: _rank(path, directory, preferred_accession),
            reverse=True,
        )[:limit]

    cdss = collect("cds")
    peps = collect("pep")
    if not cdss or not peps:
        return []

    scored: list[tuple[int, int, int, int, Path, Path, Path]] = []
    for gi, gff in enumerate(gffs):
        for ci, cds in enumerate(cdss):
            for pi, pep in enumerate(peps):
                scored.append((gi + ci + pi, gi, ci, pi, gff, cds, pep))
    scored.sort(key=lambda item: item[:4])

    triplets: list[tuple[str, str, str]] = []
    seen: set[tuple[str, str, str]] = set()
    for _score, _gi, _ci, _pi, gff, cds, pep in scored:
        names = _relative_sources(directory, gff, cds, pep)
        if names in seen:
            continue
        seen.add(names)
        triplets.append(names)
    return triplets


def sources_for(
    show_id: str,
    preferred_accession: str = "",
) -> tuple[str, str, str]:
    """Resolve a species' GFF/CDS/PEP triplet, verified by identifier agreement.

    Candidate sources are tried in order of authority (recorded override, a
    derivation manifest, an accession-grouped triplet, then the largest plausible
    files).  Each candidate must pass :func:`_triplet_consistent`; when none does,
    the caller falls back to deriving CDS/PEP from genome + GFF.
    """

    species_directory = DIRECTORIES[show_id]
    rejected: list[str] = []

    if show_id in FORCE_DERIVE:
        print(
            f"[FORCE-DERIVE] show_id={show_id} {CODES.get(show_id, '')}: "
            "published CDS/PEP use a different identifier level than the GFF; "
            "deriving from genome + GFF",
            flush=True,
        )
        raise KeyError("forced derivation (identifier levels do not match)")

    def consider(names: tuple[str, str, str], label: str) -> tuple[str, str, str] | None:
        if not _sources_exist(species_directory, names):
            rejected.append(f"{label}: files missing")
            return None
        if not _triplet_consistent(species_directory, names):
            rejected.append(f"{label}: identifiers do not match")
            return None
        return names

    override = SOURCE_OVERRIDES.get(show_id)
    if override is not None:
        chosen = consider(override, "SOURCE_OVERRIDES")
        if chosen is not None:
            return chosen
        print(
            f"[STALE-OVERRIDE] show_id={show_id} {CODES.get(show_id, '')}: "
            "the recorded override is missing or inconsistent; "
            "falling back to discovery",
            flush=True,
        )

    manifest_sources = _manifest_sources(species_directory)
    if manifest_sources is not None:
        chosen = consider(manifest_sources, "manifest")
        if chosen is not None:
            return chosen

    accession_sources = _accession_sources(species_directory, preferred_accession)
    if accession_sources is not None:
        chosen = consider(accession_sources, "accession")
        if chosen is not None:
            return chosen

    for include_alt in (False, True):
        bundle = find_bundle_files(species_directory, include_alt=include_alt)
        if bundle is None:
            continue
        names = _relative_sources(
            species_directory,
            bundle.gff,
            bundle.cds,
            bundle.pep,
        )
        chosen = consider(names, f"bundle(alt={include_alt})")
        if chosen is not None:
            return chosen

    # Last resort: enumerate plausible pairings and take the first whose ids
    # agree.  A species folder can hold a publisher protein file next to a
    # derived one, and "largest file wins" would pick the wrong partner.
    for names in _ranked_triplets(species_directory, preferred_accession):
        chosen = consider(names, "pairing")
        if chosen is not None:
            return chosen

    detail = f" (rejected: {'; '.join(rejected)})" if rejected else ""
    raise KeyError(
        f"show_id={show_id} has no identifier-consistent GFF/CDS/PEP source{detail}"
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


def _annotation_quality(path: Path) -> int:
    """Name-based confidence that a GFF is a coding annotation (higher is better).

    2 = looks like a coding annotation, 1 = neutral, 0 = looks like a repeat or
    transposon track.  Content detection cannot separate these, so the name is
    used to keep repeat tracks from outranking the real annotation by size.
    """

    name = path.name.casefold()
    if REPEAT_ANNOTATION_RE.search(name):
        return 0
    if CODING_ANNOTATION_HINT_RE.search(name):
        return 2
    return 1


def _rank(path: Path, directory: Path, preferred_accession: str) -> tuple[int, int, int, int]:
    """Preference sort key shared by candidate scanners (higher is better)."""

    return (
        _accession_bonus(path, preferred_accession),
        0 if _in_alternate_directory(path, directory) else 1,
        _annotation_quality(path),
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


def _derive_cds_pep(
    genome: Path,
    gff: Path,
    staging: Path,
    code: str,
    attempt: int,
    backend: str,
    failures: list[str],
) -> tuple[str, str, str] | None:
    """Derive CDS/PEP with the selected backend; return (cds, pep, label).

    ``auto`` runs the built-in extractor first because it streams compressed
    inputs, needs no external binary, and was verified on this project's data to
    produce a clean ORF set where gffread did not.  gffread stays available as
    an independent path and is used when the built-in extractor fails.
    """

    order = (
        ("python", "gffread")
        if backend == "auto"
        else (("python",) if backend == "python" else ("gffread",))
    )
    for engine in order:
        cds_output = staging / f"{code}.derive.{attempt}.{engine}.cds.fa"
        pep_output = staging / f"{code}.derive.{attempt}.{engine}.pep.fa"
        for leftover in (cds_output, pep_output):
            leftover.unlink(missing_ok=True)
        try:
            if engine == "python":
                extract_cds_pep_from_gff(genome, gff, cds_output, pep_output)
            else:
                gffread_extract.extract_with_gffread(
                    genome,
                    gff,
                    cds_output,
                    pep_output,
                    staging=staging / "gffread",
                )
            if not cds_output.is_file() or cds_output.stat().st_size == 0:
                raise SequenceExtractionError(
                    f"{engine} produced no CDS records"
                )
            return str(cds_output), str(pep_output), engine
        except (SequenceExtractionError, gffread_extract.GffreadError, OSError, ValueError) as error:
            failures.append(f"{engine} backend: {error}")
            for leftover in (cds_output, pep_output):
                if leftover.exists():
                    leftover.unlink(missing_ok=True)
    return None


def _genome_gff_route(
    gffs: list[Path],
    genomes: list[Path],
    staging: Path,
    code: str,
    preferred_accession: str,
    failures: list[str],
    backend: str = "auto",
) -> tuple[tuple[str, str, str], str, str] | None:
    usable: list[Path] = []
    # Format detection reads the whole file; a repeat track can be gigabytes, so
    # only the best-ranked candidates are inspected.
    for gff in gffs[:MAX_GFF_FORMAT_PROBES]:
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
        derived = _derive_cds_pep(
            genome,
            gff,
            staging,
            code,
            attempt,
            backend,
            failures,
        )
        if derived is None:
            continue
        cds_path, pep_path, engine = derived
        return (
            (str(gff), cds_path, pep_path),
            str(genome),
            f"genome+gff[{engine}]:{genome.name}+{gff.name}",
        )
    return None


def derived_sources(
    row: dict[str, object],
    code: str,
    staging: Path,
    backend: str = "auto",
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
        backend=backend,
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


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(
        description="Preprocess every complete species into four WGDI files."
    )
    parser.add_argument(
        "--lab-root",
        type=Path,
        default=None,
        help="Explicit lab root (contains 01_data/02_processed_data); default: auto-detect upward.",
    )
    parser.add_argument(
        "--workbook",
        type=Path,
        default=None,
        help="Species master workbook (.xlsx); default: <lab-root>/species*list*.xlsx.",
    )
    parser.add_argument(
        "--sheet",
        default=None,
        help="Worksheet name in the master workbook (default: first sheet containing show_id).",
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
        "--allow-scaffolds",
        action="store_true",
        help=(
            "Keep scaffold/contig-level sequences. By default they are dropped: "
            "dot plots and Ks figures must only use chromosome-level sequences."
        ),
    )
    parser.add_argument(
        "--require-complete-cds",
        action="store_true",
        help=(
            "Accept only transcripts with a start codon and a terminal stop "
            "codon. Use it when the downstream analysis (WGD/Ks) needs complete "
            "gene models instead of every translatable partial."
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
    parser.add_argument(
        "--extract-backend",
        default="auto",
        choices=list(EXTRACT_BACKENDS),
        help=(
            "How to derive CDS/PEP from genome + GFF. auto (default) uses the "
            "built-in extractor and only falls back to gffread when it fails; "
            "python forces the built-in extractor; gffread forces gffread "
            "(still rejected unless its output passes the ORF check)."
        ),
    )
    parser.add_argument(
        "--tool-check",
        action="store_true",
        help=(
            "Print the external-tool report (gffread, blastp, diamond) and exit "
            "without processing any species."
        ),
    )
    parser.add_argument(
        "--check-names",
        action="store_true",
        help=(
            "Scan 01_data for data files whose .txt/.md suffix lies about their "
            "content (e.g. a GFF3 saved as *.gff3.txt), then exit."
        ),
    )
    parser.add_argument(
        "--status",
        default="complete",
        help=(
            "Comma-separated 当前状态 values to process (default: complete). "
            "Use e.g. 'complete,not_public' to also build species whose raw "
            "inputs are already present but whose status column has not been "
            "bumped yet."
        ),
    )
    args = parser.parse_args(argv)

    if args.lab_root or args.workbook or args.sheet:
        base = args.lab_root.resolve() if args.lab_root else LAB_ROOT
        if base is None:
            try:
                base = _find_lab_root(Path.cwd())
            except RuntimeError:
                parser.error("找不到实验根，请用 --lab-root 显式指定。")
        _configure_roots(
            base,
            args.workbook.resolve() if args.workbook else None,
            sheet=args.sheet,
        )
    if LAB_ROOT is None:
        # 包不在实验树内（如 skill 安装位置）：退而从当前工作目录向上探测。
        try:
            _configure_roots(_find_lab_root(Path.cwd()))
        except RuntimeError:
            parser.error(
                "找不到实验根（需要同级存在 01_data 与 02_processed_data），请用 --lab-root 显式指定。"
            )

    lab_root = _require(LAB_ROOT, "LAB_ROOT")
    raw_root = _require(RAW_ROOT, "RAW_ROOT")
    output_root = _require(OUTPUT_ROOT, "OUTPUT_ROOT")
    global CODES, DIRECTORIES, _SPECIES_DIR_INDEX
    _SPECIES_DIR_INDEX = None
    CODES = read_codes()
    DIRECTORIES = raw_directories()

    if args.tool_check:
        from pgci_preprocess.toolchain import dump_report

        print(dump_report(["gffread", "blastp", "makeblastdb", "diamond"]))
        gffread = gffread_extract.gffread_tool()
        print(
            "gffread backend: "
            + (gffread.describe() if gffread.available else "not installed (built-in extractor will be used)")
        )
        return 0

    if args.check_names:
        findings = scan_misnamed(raw_root)
        if not findings:
            print(f"[CHECK-NAMES] OK: no data disguised as .txt/.md under {raw_root}")
            return 0
        print(f"[CHECK-NAMES] {len(findings)} file(s) carry data under a .txt/.md name:")
        for item in findings:
            print(
                f"  {item.size / 1e6:>9.1f} MB  {item.kind:<17} "
                f"{item.path.relative_to(raw_root)}"
            )
            if item.suggested_name:
                print(f"  {'':>9}     -> {item.suggested_name}")
        print(
            "\nDiscovery sniffs content, so these still work, but rename them "
            "(python -m pgci_preprocess.cli misnamed-data --root <dir> --fix) "
            "so the next reader is not misled."
        )
        return 1

    stale = _sweep_stale_staging()
    if stale:
        print(f"[SWEEP] removed {len(stale)} stale staging dir(s): {', '.join(stale[:5])}")
    selected = {
        item.strip()
        for item in args.species.split(",")
        if item.strip()
    }
    statuses = {
        item.strip()
        for item in args.status.split(",")
        if item.strip()
    }
    rows = [
        row
        for row in read_status_rows()
        if str(row["当前状态"]).strip() in statuses
        and (not selected or str(row["show_id"]) in selected)
    ]
    if not rows:
        print(
            f"[ERROR] no species matched status={','.join(sorted(statuses))} "
            f"species={args.species or '<all>'}",
            file=sys.stderr,
        )
        return 2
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
    scaffold_reports: list[dict[str, object]] = []
    threshold_exceptions: list[dict[str, object]] = []
    backfilled_qc: list[str] = []
    for row in rows:
        code = CODES[str(row["show_id"])]
        register_order(code, str(row.get("目") or ""))
        existing = validate_output(code)
        output_present = species_output_dir(code).exists()
        if existing is not None and not args.rerun_all:
            if ensure_qc(
                code,
                existing,
                show_id=str(row["show_id"]),
                species=str(row["物种"]),
            ):
                backfilled_qc.append(code)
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
                    dir=_staging_parent(),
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
                if not _triplet_consistent(species_directory, sources):
                    pending.append(
                        {
                            "show_id": str(row["show_id"]),
                            "code": code,
                            "species": row["物种"],
                            "error": (
                                "gtf_conversion: converted GFF identifiers do "
                                "not agree with the registered CDS/PEP"
                            ),
                        }
                    )
                    print(
                        f"[DERIVE-FAIL] {code} show_id={row['show_id']} "
                        "error=gtf_conversion: identifiers do not agree",
                        flush=True,
                    )
                    continue
                source_route = f"gtf:{gtf_sources[0]}"
            elif sources is None:
                # No GFF/CDS/PEP triplet: derive one from a GBFF record or
                # from a genome FASTA plus a coding GFF.  A raw file that cannot
                # be converted is reported as pending, never as a batch crash.
                temporary_derived = tempfile.TemporaryDirectory(
                    prefix=f"_derive_{code}_",
                    dir=_staging_parent(),
                )
                try:
                    sources, genome_source, source_route = derived_sources(
                        row,
                        code,
                        Path(temporary_derived.name),
                        backend=args.extract_backend,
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
            group = order_dir_name(code)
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
                project_root=lab_root,
                # 目级布局：四件套落到 02_processed_data/<中文目>_<拉丁目>/<缩写>/。
                # 包内所有输出路径都是 project_root / analysis_dirname / code，
                # 所以这里给相对子路径即可，不必改包本身。
                analysis_dirname=(
                    f"{output_root.name}/{group}" if group else output_root.name
                ),
                write_reports=False,
                write_qc=True,
                accession_policy="legacy",
                format_exceptions=load_format_exceptions(PIPELINE_ROOT),
                min_genes_per_sequence=minimum_genes,
                min_length_bp_per_sequence=minimum_length_bp,
                target_gene_coverage=args.target_coverage,
                max_sequences=args.max_sequences,
                require_complete_cds=args.require_complete_cds,
                exclude_scaffolds=not args.allow_scaffolds,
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
            stale_marker = species_output_dir(code) / LOW_RETENTION_MARKER
            if stale_marker.is_file():
                stale_marker.unlink()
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
                marker = species_output_dir(code) / LOW_RETENTION_MARKER
                marker.write_text(
                    f"ratio={ratio}\nfloor={retention_floor}\n",
                    encoding="utf-8",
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
        scaffold_dropped = (result.get("excluded_scaffolds") or 0) if result else 0
        if scaffold_dropped:
            scaffold_reports.append(
                {
                    "show_id": species.show_id,
                    "code": code,
                    "species": species.species,
                    "excluded_scaffolds": scaffold_dropped,
                }
            )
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
            marker = species_output_dir(code) / LOW_RETENTION_MARKER
            if marker.is_file():
                marker.unlink()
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
        "scaffolds_dropped": scaffold_reports,
        "threshold_exceptions": threshold_exceptions,
        "backfilled_qc": backfilled_qc,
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


CODES: dict[str, str] = read_codes() if NAMES_PATH.is_file() else {}
DIRECTORIES: dict[str, Path] = (
    raw_directories() if RAW_ROOT is not None and RAW_ROOT.is_dir() else {}
)


if __name__ == "__main__":
    raise SystemExit(main())
