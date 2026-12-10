from __future__ import annotations

from pathlib import Path

from pgci_preprocess.legacy_convert import find_bundle_files


def _touch(path: Path, size: int) -> Path:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text("x" * size, encoding="utf-8")
    return path


def test_bundle_pairs_cds_and_pep_with_the_chosen_gff_accession(tmp_path: Path) -> None:
    """A larger unrelated assembly must not override the GFF's own accession."""

    folder = tmp_path / "species"
    # The reference GFF is smaller than the decoy one, but it is the one whose
    # accession the CDS/PEP pair below shares.
    _touch(folder / "GCF_000000001.1_ref.gff3", 100)
    _touch(folder / "GCF_999999999.1_decoy.gff3", 500)
    _touch(folder / "GCF_000000001.1_ref.cds.fa", 10)
    _touch(folder / "GCF_999999999.1_decoy.cds.fa", 900)
    _touch(folder / "GCF_000000001.1_ref.pep.fa", 10)
    _touch(folder / "GCF_999999999.1_decoy.pep.fa", 900)

    bundle = find_bundle_files(folder)

    assert bundle is not None
    # The GFF is still chosen by size: that is the documented rule.
    assert bundle.gff.name == "GCF_999999999.1_decoy.gff3"
    # CDS/PEP must follow the GFF's accession rather than their own size.
    assert bundle.cds.name == "GCF_999999999.1_decoy.cds.fa"
    assert bundle.pep.name == "GCF_999999999.1_decoy.pep.fa"


def test_bundle_does_not_mix_versions_when_gff_is_the_smaller_file(
    tmp_path: Path,
) -> None:
    folder = tmp_path / "species"
    _touch(folder / "GCF_000000002.1_v2.gff3", 400)
    _touch(folder / "GCF_000000001.1_v1.gff3", 100)
    _touch(folder / "GCF_000000001.1_v1.cds.fa", 900)
    _touch(folder / "GCF_000000001.1_v1.pep.fa", 900)
    _touch(folder / "GCF_000000002.1_v2.cds.fa", 50)
    _touch(folder / "GCF_000000002.1_v2.pep.fa", 50)

    bundle = find_bundle_files(folder)

    assert bundle is not None
    assert bundle.gff.name == "GCF_000000002.1_v2.gff3"
    assert bundle.cds.name == "GCF_000000002.1_v2.cds.fa"
    assert bundle.pep.name == "GCF_000000002.1_v2.pep.fa"


def test_bundle_falls_back_to_largest_when_no_accession_matches(
    tmp_path: Path,
) -> None:
    folder = tmp_path / "species"
    _touch(folder / "annotation.gff3", 100)
    _touch(folder / "small.cds.fa", 10)
    _touch(folder / "large.cds.fa", 900)
    _touch(folder / "small.pep.fa", 10)
    _touch(folder / "large.pep.fa", 900)

    bundle = find_bundle_files(folder)

    assert bundle is not None
    assert bundle.cds.name == "large.cds.fa"
    assert bundle.pep.name == "large.pep.fa"
