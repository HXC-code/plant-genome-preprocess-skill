from __future__ import annotations

from pathlib import Path

from pgci_preprocess.plot_labels import abbreviate, label_for, load_labels, slug


def test_latin_name_is_abbreviated_for_plot_labels(tmp_path: Path) -> None:
    table = tmp_path / "code" / "resources" / "species_abbreviations.tsv"
    table.parent.mkdir(parents=True)
    table.write_text(
        "show_id\tlatin_name\tabbreviation\n"
        "1\tOryza sativa\tOsa\n"
        "2\tZea mays subsp. mays\tZma\n",
        encoding="utf-8",
    )

    labels = load_labels(tmp_path)

    assert abbreviate("Oryza sativa") == "O. sativa"
    assert abbreviate("Zea mays subsp. mays") == "Z. mays subsp. mays"
    assert label_for("Osa", labels) == "O. sativa"
    assert label_for("missing", labels) == "missing"
    assert slug("O. sativa") == "O_sativa"
