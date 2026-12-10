"""Derive CDS/PEP with gffread as an alternative to the built-in extractor.

The pure-Python extractor in :mod:`pgci_preprocess.sequence_extract` is the
default because it streams compressed inputs and needs no external binary.
gffread is offered as a second, independent implementation: it tolerates some
annotation quirks the Python reader rejects, and it is the field-standard tool
for ``genome + GFF -> CDS/PEP``.

Three facts about gffread shape this module and were verified on real data:

* some builds cannot read compressed input at all, so ``.gz`` inputs are staged
  to plain files first;
* it needs seekable plain FASTA, therefore staging happens on disk, never in
  memory;
* it names FASTA records after the **transcript**, while the pipeline looks
  sequences up by **protein id**.  Records are therefore renamed through the
  parsed GFF before they are handed on, and a mapping that does not cover the
  annotation is treated as a failure so the caller can fall back instead of
  silently dropping genes.
"""

from __future__ import annotations

import gzip
import bz2
import lzma
import os
import shutil
import tempfile
from collections import Counter
from dataclasses import dataclass, field
from pathlib import Path

from pgci_preprocess.gff_formats import parse_with_adapter
from pgci_preprocess.toolchain import ToolLocation, find_tool, run_tool

GFFREAD_ENV = "GFFREAD"
#: Minimum share of gffread records that must map back to the annotation before
#: the output is accepted.  Below this the run is treated as unusable.
MIN_MAPPING_FRACTION = 0.95
#: Minimum share of derived CDS records that must be a clean ORF (length a
#: multiple of three and consistent with the emitted protein).  gffread was
#: observed to emit frame-broken CDS for some annotations (notably ones whose
#: CDS phase values the Python reader handles correctly), so the output is
#: never trusted without this check.
MIN_ORF_FRACTION = 0.95


class GffreadError(RuntimeError):
    """gffread is missing, failed, or produced unusable output."""


@dataclass(frozen=True, slots=True)
class GffreadResult:
    cds_path: Path
    pep_path: Path
    genome_path: Path
    gff_path: Path
    counts: dict[str, int] = field(default_factory=dict)
    warnings: list[str] = field(default_factory=list)
    tool: str = ""


def gffread_tool(override: str = "") -> ToolLocation:
    return find_tool("gffread", override=override, env_var=GFFREAD_ENV)


def available(override: str = "") -> bool:
    return gffread_tool(override).available


_OPENERS = {
    ".gz": gzip.open,
    ".bz2": bz2.open,
    ".xz": lzma.open,
}


def _decompress_to(source: Path, destination: Path) -> None:
    """Stream a compressed file to plain text without loading it in memory."""

    suffix = source.suffix.casefold()
    if suffix == ".gz":
        with gzip.open(source, "rb") as reader, destination.open("wb") as writer:
            shutil.copyfileobj(reader, writer, length=8 * 1024 * 1024)
    elif suffix == ".bz2":
        with bz2.open(source, "rb") as reader, destination.open("wb") as writer:
            shutil.copyfileobj(reader, writer, length=8 * 1024 * 1024)
    elif suffix == ".xz":
        with lzma.open(source, "rb") as reader, destination.open("wb") as writer:
            shutil.copyfileobj(reader, writer, length=8 * 1024 * 1024)
    else:
        shutil.copyfile(source, destination)


def _stage_plain(source: Path, staging: Path, label: str) -> Path:
    """Return a staged copy of ``source`` inside ``staging``.

    gffread writes a ``.fai`` index next to every FASTA it reads, so pointing it
    at raw input would modify the immutable download tree.  Inputs are therefore
    always staged: a hardlink when the volume allows it (instant, no extra disk)
    and a real copy otherwise.
    """

    if not source.is_file() or source.stat().st_size == 0:
        raise GffreadError(f"{label} input is missing or empty: {source}")
    suffix = source.suffix.casefold()
    compressed = suffix in _OPENERS
    if compressed:
        destination = staging / f"{label}{_plain_suffix(source, suffix)}"
        _decompress_to(source, destination)
        return destination

    destination = staging / f"{label}{source.suffix or '.fa'}"
    if destination.exists():
        destination.unlink()
    try:
        os.link(source, destination)
        return destination
    except OSError:
        pass
    shutil.copyfile(source, destination)
    return destination


def _plain_suffix(source: Path, compressed_suffix: str) -> str:
    inner = source.with_suffix("").suffix.casefold()
    if inner in {".fa", ".fasta", ".fna", ".fas"}:
        return ".fa"
    if inner in {".gff", ".gff3", ".gtf"}:
        return inner
    return ".txt"


def _mapping_from_annotation(gff: Path) -> dict[str, str]:
    """Map gffread's record keys (transcript-oriented) to pipeline protein ids."""

    parsed = parse_with_adapter(gff).data
    mapping: dict[str, str] = {}
    for transcript in parsed.transcripts.values():
        proteins = sorted(transcript.protein_ids)
        if len(proteins) == 1:
            target = proteins[0]
        elif not proteins:
            # No protein_id in the annotation: the pipeline resolves the key
            # from the transcript itself, so keep the transcript id.
            target = transcript.source_id
        else:
            continue
        if not target:
            continue
        for candidate in (
            transcript.source_id,
            transcript.transcript_id,
            transcript.name,
        ):
            if candidate:
                mapping.setdefault(candidate, target)
    return mapping


def _rename_fasta(
    source: Path,
    destination: Path,
    mapping: dict[str, str],
    counts: Counter[str],
) -> set[str]:
    """Rewrite record ids through ``mapping``; return the ids written."""

    written: set[str] = set()
    current: list[str] = []
    current_id = ""
    with source.open(encoding="utf-8", errors="replace") as reader, destination.open(
        "w", encoding="utf-8", newline="\n"
    ) as writer:

        def flush() -> None:
            nonlocal current_id, current
            if not current_id:
                return
            if current_id in written:
                counts["duplicate_after_rename"] += 1
            else:
                written.add(current_id)
                writer.write(f">{current_id}\n")
                sequence = "".join(current)
                for offset in range(0, len(sequence), 80):
                    writer.write(sequence[offset : offset + 80] + "\n")
            current_id = ""
            current = []

        for line in reader:
            text = line.rstrip("\r\n")
            if not text:
                continue
            if text.startswith(">"):
                flush()
                raw = text[1:].strip()
                key = raw.split(None, 1)[0] if raw else ""
                counts["records"] += 1
                if key in mapping:
                    current_id = mapping[key]
                    counts["mapped"] += 1
                else:
                    counts["unmapped"] += 1
                    current_id = ""
                continue
            if current_id:
                current.append(text.strip())
        flush()
    return written


def _read_fasta_records(path: Path) -> dict[str, str]:
    records: dict[str, str] = {}
    key = ""
    chunks: list[str] = []
    with path.open(encoding="utf-8", errors="replace") as handle:
        for line in handle:
            text = line.rstrip("\r\n")
            if text.startswith(">"):
                if key:
                    records[key] = "".join(chunks)
                key = text[1:].split(None, 1)[0] if text[1:].strip() else ""
                chunks = []
            elif key:
                chunks.append(text.strip())
    if key:
        records[key] = "".join(chunks)
    return records


def _orf_quality(cds_path: Path, pep_path: Path) -> tuple[int, int]:
    """Return (records checked, records that translate cleanly)."""

    from pgci_preprocess.sequence import translate_cds

    cds_records = _read_fasta_records(cds_path)
    pep_records = _read_fasta_records(pep_path)
    checked = 0
    clean = 0
    for key, cds in cds_records.items():
        protein = pep_records.get(key)
        if protein is None:
            continue
        checked += 1
        if len(cds) % 3:
            continue
        translated = translate_cds(cds.upper(), 1).rstrip("*")
        if translated == protein.rstrip("*"):
            clean += 1
    return checked, clean


def available_disk_bytes(path: Path) -> int:
    try:
        return shutil.disk_usage(path).free
    except OSError:
        return 0


def extract_with_gffread(
    genome_path: Path | str,
    gff_path: Path | str,
    cds_output: Path | str,
    pep_output: Path | str,
    *,
    staging: Path | str | None = None,
    tool: ToolLocation | None = None,
    keep_staging: bool = False,
) -> GffreadResult:
    """Derive CDS and PEP with gffread and rename records for this pipeline.

    Raises :class:`GffreadError` for every condition that should make the caller
    fall back to the built-in extractor: no gffread, unusable inputs, a failing
    run, empty output, or a record-id mapping that does not cover the
    annotation.
    """

    genome = Path(genome_path)
    gff = Path(gff_path)
    cds_out = Path(cds_output)
    pep_out = Path(pep_output)
    located = tool or gffread_tool()
    if not located.available:
        raise GffreadError("gffread is not available on this machine")
    if cds_out.exists() or pep_out.exists():
        raise GffreadError(
            "derived CDS/PEP already exist; refusing to overwrite them"
        )

    wrapper = None
    if staging is None:
        wrapper = tempfile.TemporaryDirectory(prefix="pgci_gffread_")
        staging_dir = Path(wrapper.name)
    else:
        staging_dir = Path(staging)
        staging_dir.mkdir(parents=True, exist_ok=True)

    try:
        counts: Counter[str] = Counter()
        # gffread needs a plain, seekable FASTA; compressed genomes are huge and
        # were observed to exhaust RAM-backed temp mounts, so pick the staging
        # directory deliberately and report when space is tight.
        staged_genome = _stage_plain(genome, staging_dir, "genome")
        staged_gff = _stage_plain(gff, staging_dir, "annotation")
        needed = max(0, staged_genome.stat().st_size - 64 * 1024 * 1024)
        if wrapper is not None and available_disk_bytes(staging_dir) < needed:
            raise GffreadError(
                f"not enough free space in {staging_dir} to stage "
                f"{staged_genome.name}; pass a staging directory on a larger disk"
            )

        raw_cds = staging_dir / "gffread.cds.fa"
        raw_pep = staging_dir / "gffread.pep.fa"
        arguments = [
            "-g",
            str(staged_genome),
            str(staged_gff),
            "-x",
            str(raw_cds),
            "-y",
            str(raw_pep),
        ]
        code, output = run_tool(located, arguments)
        if code != 0:
            raise GffreadError(
                f"gffread exited {code}: {output.strip()[:500]}"
            )
        for path in (raw_cds, raw_pep):
            if not path.is_file() or path.stat().st_size == 0:
                raise GffreadError(
                    f"gffread produced no records ({path.name} missing or empty); "
                    f"output: {output.strip()[:300]}"
                )

        mapping = _mapping_from_annotation(staged_gff)
        if not mapping:
            raise GffreadError(
                "the annotation declares no resolvable transcript identifiers"
            )
        cds_ids = _rename_fasta(raw_cds, cds_out, mapping, counts)
        pep_ids = _rename_fasta(raw_pep, pep_out, mapping, counts)
        if not cds_ids or not pep_ids:
            raise GffreadError(
                "no gffread record could be mapped back to a pipeline gene id"
            )
        only_cds = cds_ids - pep_ids
        only_pep = pep_ids - cds_ids
        if only_cds or only_pep:
            raise GffreadError(
                "CDS and PEP disagree after renaming: "
                f"cds-only={len(only_cds)} pep-only={len(only_pep)}"
            )
        mapped_fraction = counts["mapped"] / max(1, counts["records"])
        if mapped_fraction < MIN_MAPPING_FRACTION:
            raise GffreadError(
                "gffread record ids only partially match the annotation: "
                f"{counts['mapped']}/{counts['records']} "
                f"({mapped_fraction:.1%} < {MIN_MAPPING_FRACTION:.0%})"
            )

        warnings: list[str] = []
        checked, clean = _orf_quality(cds_out, pep_out)
        if checked == 0:
            raise GffreadError("gffread output could not be cross-checked (no pairs)")
        orf_fraction = clean / checked
        if orf_fraction < MIN_ORF_FRACTION:
            raise GffreadError(
                "gffread CDS/PEP output is not a clean ORF set: "
                f"{clean}/{checked} records translate consistently "
                f"({orf_fraction:.1%} < {MIN_ORF_FRACTION:.0%}). "
                "The annotation was probably read differently than its CDS "
                "coordinates imply; use the built-in extractor (--extract-backend "
                "python) instead of gffread for this species."
            )
        if orf_fraction < 1.0:
            warnings.append(
                f"{checked - clean} gffread record(s) did not translate cleanly "
                f"({orf_fraction:.1%} clean)"
            )
        if counts["unmapped"]:
            warnings.append(
                f"{counts['unmapped']} gffread record(s) had no annotation match "
                "and were dropped"
            )
        if counts["duplicate_after_rename"]:
            warnings.append(
                f"{counts['duplicate_after_rename']} duplicate record id(s) were "
                "collapsed while renaming"
            )
        result_counts = {
            "gffread_records": counts["records"],
            "mapped_records": counts["mapped"],
            "unmapped_records": counts["unmapped"],
            "cds_records": len(cds_ids),
            "pep_records": len(pep_ids),
            "orf_checked": checked,
            "orf_clean": clean,
        }
        return GffreadResult(
            cds_path=cds_out,
            pep_path=pep_out,
            genome_path=genome,
            gff_path=gff,
            counts=result_counts,
            warnings=warnings,
            tool=located.describe(),
        )
    finally:
        if wrapper is not None and not keep_staging:
            wrapper.cleanup()


def convert_annotation(
    gff_path: Path | str,
    output_path: Path | str,
    *,
    target: str = "gtf",
    tool: ToolLocation | None = None,
    staging: Path | str | None = None,
) -> Path:
    """Convert an annotation with gffread: ``gtf`` or ``bed`` output.

    ``gtf`` uses ``-T`` (GFF3/GTF -> GTF2); ``bed`` uses ``--bed``.
    """

    gff = Path(gff_path)
    destination = Path(output_path)
    located = tool or gffread_tool()
    if not located.available:
        raise GffreadError("gffread is not available on this machine")
    target = target.casefold()
    if target not in {"gtf", "bed"}:
        raise GffreadError("target must be 'gtf' or 'bed'")

    wrapper = None
    if staging is None:
        wrapper = tempfile.TemporaryDirectory(prefix="pgci_gffread_conv_")
        staging_dir = Path(wrapper.name)
    else:
        staging_dir = Path(staging)
        staging_dir.mkdir(parents=True, exist_ok=True)
    try:
        staged = _stage_plain(gff, staging_dir, "annotation")
        destination.parent.mkdir(parents=True, exist_ok=True)
        flag = "-T" if target == "gtf" else "--bed"
        # gffread writes ``-T``/``--bed`` output to stdout.
        code, output = run_tool(located, [flag, str(staged)])
        if code != 0:
            raise GffreadError(f"gffread exited {code}: {output.strip()[:500]}")
        if not output.strip():
            raise GffreadError("gffread produced no output")
        destination.write_text(output, encoding="utf-8", newline="\n")
        return destination
    finally:
        if wrapper is not None:
            wrapper.cleanup()
