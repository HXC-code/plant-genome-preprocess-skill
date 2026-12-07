"""Detect data files whose suffix does not describe their content.

Motivation (2026-12-03): the lab tree contained a 54 MB GFF3 named
``Genemodel_Sflavescens.gff3.txt``.  Because every discovery step keyed on the
suffix, that annotation was invisible to the pipeline, and the species silently
fell back to a five-column simplified GFF.  A publisher-named
``*.annotations.txt`` table had the same shape.

The rule this module enforces is: **content decides, suffix is only a hint**.
``scan`` reports every data-bearing file whose suffix lies about its content;
``apply`` renames the ones where the suffix was clearly appended, and leaves
publisher names alone when the data kind has no truthfully matching suffix.
"""

from __future__ import annotations

import bz2
import gzip
import lzma
import re
from dataclasses import dataclass
from pathlib import Path

SAMPLE_BYTES = 64 * 1024
DATA_KINDS = {"gff3", "gtf", "fasta", "genbank", "annotation_table"}
#: Suffixes that claim to be plain text and therefore must be checked.
SUSPECT_SUFFIXES = {".txt", ".md"}

GFF3_SUFFIXES = {".gff3", ".gff"}
FASTA_SUFFIXES = {".fa", ".fasta", ".fna", ".fas"}
GTF_SUFFIXES = {".gtf"}
TABLE_SUFFIXES = {".tsv", ".csv"}
GENBANK_SUFFIXES = {".gbff", ".gbk", ".gb"}

GTF_FEATURES = {"gene", "transcript", "exon", "CDS", "start_codon", "stop_codon", "five_prime_utr", "three_prime_utr"}
#: Feature labels that only appear in a 9-column coordinate hierarchy.  Used to
#: recognise GFF3 written without its ``##gff-version`` pragma, which older
#: supplementary files often omit.
GFF_FEATURES = {
    "gene",
    "mRNA",
    "transcript",
    "exon",
    "CDS",
    "region",
    "five_prime_UTR",
    "three_prime_UTR",
    "tRNA",
    "rRNA",
    "ncRNA",
    "pseudogene",
    "pseudogenic_transcript",
}
GTF_ATTRIBUTE_RE = re.compile(r'\b(gene_id|transcript_id)\s+"')


@dataclass(frozen=True, slots=True)
class MisnamedFile:
    path: Path
    kind: str
    size: int
    #: ``None`` when the current name is the publisher's own and carries no lie.
    suggested_name: str | None

    @property
    def fixable(self) -> bool:
        return self.suggested_name is not None

    def as_dict(self) -> dict[str, object]:
        return {
            "path": str(self.path),
            "kind": self.kind,
            "size": self.size,
            "suggested_name": self.suggested_name,
            "fixable": self.fixable,
        }


def _read_head(path: Path) -> str:
    suffix = path.suffix.casefold()
    try:
        if suffix == ".gz":
            with gzip.open(path, "rt", encoding="utf-8", errors="replace") as handle:
                return handle.read(SAMPLE_BYTES)
        if suffix == ".bz2":
            with bz2.open(path, "rt", encoding="utf-8", errors="replace") as handle:
                return handle.read(SAMPLE_BYTES)
        if suffix == ".xz":
            with lzma.open(path, "rt", encoding="utf-8", errors="replace") as handle:
                return handle.read(SAMPLE_BYTES)
        with path.open("r", encoding="utf-8", errors="replace") as handle:
            return handle.read(SAMPLE_BYTES)
    except OSError:
        return ""


def sniff_kind(path: Path) -> str:
    """Classify a file by content: gff3 / gtf / fasta / genbank / annotation_table / text."""

    head = _read_head(path)
    if not head:
        return "text"
    lines = [line.rstrip("\r\n") for line in head.splitlines()]
    first = next((line for line in lines if line.strip()), "")
    if first.startswith("##gff-version") or first.startswith("##sequence-region"):
        return "gff3"
    if first.startswith("LOCUS"):
        return "genbank"
    if first.startswith(">"):
        return "fasta"

    tabbed = [line for line in lines if "\t" in line and line.strip()]
    if len(tabbed) >= 3:
        rows = [line.split("\t") for line in tabbed]
        nine_column = [row for row in rows if len(row) == 9]
        if nine_column:
            features = {row[2] for row in nine_column}
            if features & GTF_FEATURES and any(
                GTF_ATTRIBUTE_RE.search(line) for line in tabbed[:20]
            ):
                return "gtf"
            if features & GFF_FEATURES:
                return "gff3"
        widths = [len(row) for row in rows]
        consistent = len(set(widths)) == 1 and widths[0] >= 5
        if consistent or widths[0] >= 10:
            return "annotation_table"
    return "text"


def _append_suffix(name: str, suffix: str) -> str:
    return name + suffix


def suggested_name(path: Path, kind: str) -> str | None:
    """Return the honest filename for ``kind``, or ``None`` when none is needed."""

    name = path.name
    stem = path.stem
    lowered = name.casefold()

    if kind == "gff3":
        if lowered.endswith(".gff3.txt"):
            return name[: -len(".txt")]
        if lowered.endswith(".gff.txt"):
            return name[: -len(".txt")]
        return _append_suffix(name, ".gff3")
    if kind == "gtf":
        if lowered.endswith(".gtf.txt"):
            return name[: -len(".txt")]
        return _append_suffix(name, ".gtf")
    if kind == "fasta":
        for tail in (".fa.txt", ".fasta.txt", ".fna.txt", ".fas.txt"):
            if lowered.endswith(tail):
                return name[: -len(".txt")]
        return _append_suffix(name, ".fasta")
    if kind == "genbank":
        if lowered.endswith(".gbff.txt"):
            return name[: -len(".txt")]
        return _append_suffix(name, ".gbff")
    if kind == "annotation_table":
        if lowered.endswith(".tsv") or lowered.endswith(".csv"):
            return None
        if lowered.endswith(".txt"):
            return stem + ".tsv"
        return _append_suffix(name, ".tsv")
    return None


def scan(root: Path | str, *, suffixes: set[str] | None = None) -> list[MisnamedFile]:
    """Report every data file under ``root`` whose suffix misrepresents it."""

    root = Path(root)
    suspects = SUSPECT_SUFFIXES if suffixes is None else suffixes
    findings: list[MisnamedFile] = []
    for path in sorted(root.rglob("*")):
        if not path.is_file():
            continue
        if path.suffix.casefold() not in suspects:
            continue
        kind = sniff_kind(path)
        if kind not in DATA_KINDS:
            continue
        target = suggested_name(path, kind)
        if target is not None and target == path.name:
            continue
        findings.append(
            MisnamedFile(
                path=path,
                kind=kind,
                size=path.stat().st_size,
                suggested_name=target,
            )
        )
    return findings


def apply(findings: list[MisnamedFile], *, keep_original: bool = False) -> list[Path]:
    """Rename fixable findings in place. Returns the paths that were renamed."""

    renamed: list[Path] = []
    for finding in findings:
        if not finding.fixable or not finding.suggested_name:
            continue
        target = finding.path.with_name(finding.suggested_name)
        if target.exists():
            raise FileExistsError(f"refusing to overwrite {target}")
        if keep_original:
            raise ValueError("keep_original is not supported; use a copy step first")
        finding.path.rename(target)
        renamed.append(target)
    return renamed
