"""Tests for standalone wgdi-run, human-selected inter-species pairs, doctor, and bug fixes."""

from __future__ import annotations

import importlib
import subprocess
import sys
from pathlib import Path

import pytest

from pgci_preprocess import scan, wgdi_integrity, wgdi_run
from pgci_preprocess.doctor import run_doctor

PNG_MAGIC = b"\x89PNG\r\n\x1a\n"
KS_HEADER = "id1\tid2\tka_NG86\tks_NG86\tka_YN00\tks_YN00\n"
KS_BODY = "Ath1g0001\tOsa1g0001\t0.1\t0.2\t0.1\t0.2\n"


def _make_bundle(root: Path, code: str) -> Path:
    bundle = root / code
    bundle.mkdir(parents=True, exist_ok=True)
    (bundle / f"{code}.pep").write_text(f">{code}1g0001\nMA\n", encoding="utf-8")
    (bundle / f"{code}.cds").write_text(f">{code}1g0001\nATGGCTTAA\n", encoding="utf-8")
    (bundle / f"{code}.new.gff").write_text(
        f"1\t{code}1g0001\t10\t18\t+\t1\tg1\n", encoding="utf-8"
    )
    (bundle / f"{code}.lens").write_text("1\t1000\t1\n", encoding="utf-8")
    return bundle


def test_scan_supports_single_bundle_and_skips_lab_exclusions_outside_lab(
    tmp_path: Path, capsys
) -> None:
    # "Tal" is in pipeline/resources/wgdi_scaffold_excluded.tsv; outside a lab tree it must NOT be excluded.
    data_root = tmp_path / "external_bundles"
    tal_bundle = _make_bundle(data_root, "Tal")
    _make_bundle(data_root, "Osa")

    # Single bundle as --data-root
    single = scan.discover_species(tal_bundle)
    assert len(single) == 1 and single[0]["code"] == "Tal"

    manifest = tmp_path / "sel.tsv"
    assert scan.main(["--data-root", str(data_root), "--out", str(manifest)]) == 0
    out = capsys.readouterr().out
    assert "Tal" in out and "Osa" in out
    assert "Tal" in manifest.read_text(encoding="utf-8")


def test_wgdi_run_standalone_dry_run_and_manifest_mutex(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, capsys
) -> None:
    data_root = tmp_path / "bundles"
    _make_bundle(data_root, "Ath")
    _make_bundle(data_root, "Osa")
    out_dir = tmp_path / "wgd_out"

    for name in (
        "LAB", "DATA_ROOT", "PUB_ROOT", "PUB_DOT", "PUB_KS", "WORK_ROOT",
        "BATCH", "LEGACY_WORK", "STATUS_PATH", "RUN_LOG", "MPL_CACHE",
    ):
        monkeypatch.setattr(wgdi_run, name, None)
    monkeypatch.chdir(tmp_path)

    # Standalone --data-root + --output-dir works without any 01_data/02_processed_data lab root.
    rc = wgdi_run.main(
        ["--data-root", str(data_root), "--output-dir", str(out_dir), "--dry-run"]
    )
    assert rc == 0
    text = capsys.readouterr().out
    assert "Ath" in text and "Osa" in text

    # --manifest combined with --codes must fail argparse with exit code 2.
    manifest = tmp_path / "manifest.tsv"
    scan.write_manifest(scan.discover_species(data_root), manifest)
    with pytest.raises(SystemExit) as exc:
        wgdi_run.main(["--manifest", str(manifest), "--codes", "Ath", "--dry-run"])
    assert exc.value.code == 2


def test_write_config_abbreviates_latin_names(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    monkeypatch.setattr(wgdi_run, "MPL_CACHE", tmp_path / "mpl")
    runner = wgdi_run.Runner(Path(sys.executable), 1, 1, 1, False)
    conf = runner.write_config("Osa", "Oryza sativa", tmp_path)
    text = conf.read_text(encoding="utf-8")
    assert "genome1_name = O. sativa" in text
    assert "genome2_name = O. sativa" in text


def test_wgdi_run_returns_nonzero_when_species_fails(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    data_root = tmp_path / "bundles"
    _make_bundle(data_root, "Ath")
    out_dir = tmp_path / "out"

    monkeypatch.setattr(wgdi_run, "_resolve_diamond", lambda: Path(sys.executable))
    monkeypatch.setattr(wgdi_run, "_resolve_perl_bin", lambda: None)
    monkeypatch.setattr(wgdi_run, "resolve_python", lambda: Path(sys.executable))
    monkeypatch.setattr(
        wgdi_run.Runner,
        "ensure_blast",
        lambda self, code, folder: (_ for _ in ()).throw(RuntimeError("boom")),
    )

    rc = wgdi_run.main(
        [
            "--data-root",
            str(data_root),
            "--output-dir",
            str(out_dir),
            "--stage",
            "dotplot",
            "--workers",
            "1",
        ]
    )
    assert rc == 1


def test_inter_species_pair_selection_and_execution(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, capsys
) -> None:
    data_root = tmp_path / "bundles"
    _make_bundle(data_root, "Ath")
    _make_bundle(data_root, "Osa")
    _make_bundle(data_root, "Vvi")
    out_dir = tmp_path / "wgd_out"

    # Self pair A:A must fail cleanly
    with pytest.raises(SystemExit):
        wgdi_run.main(["--data-root", str(data_root), "--pair", "Ath:Ath", "--dry-run"])

    # Unknown species code must fail cleanly
    with pytest.raises(SystemExit):
        wgdi_run.main(["--data-root", str(data_root), "--pair", "Ath:Xxx", "--dry-run"])

    # icl-raw rejected in inter-species mode
    with pytest.raises(SystemExit) as exc:
        wgdi_run.main(
            ["--data-root", str(data_root), "--pair", "Ath:Osa", "--stage", "icl-raw"]
        )
    assert exc.value.code == 2

    # pairs-file dry-run preview
    pairs_file = tmp_path / "pairs.tsv"
    pairs_file.write_text("code1\tcode2\nAth\tOsa\nAth\tVvi\n", encoding="utf-8")
    assert (
        wgdi_run.main(
            ["--data-root", str(data_root), "--pairs-file", str(pairs_file), "--dry-run"]
        )
        == 0
    )
    preview = capsys.readouterr().out
    assert "Ath\tOsa" in preview and "Ath\tVvi" in preview
    assert "Osa\tVvi" not in preview

    # Full mocked inter-species execution for Ath:Osa
    monkeypatch.setattr(wgdi_run, "_resolve_diamond", lambda: Path(sys.executable))
    monkeypatch.setattr(wgdi_run, "_resolve_perl_bin", lambda: None)
    monkeypatch.setattr(wgdi_run, "resolve_python", lambda: Path(sys.executable))

    def fake_ensure_pair_blast(self, code_a, code_b, prefix, folder):
        (folder / f"{prefix}.blast").write_text("Ath1g0001\tOsa1g0001\t90\n", encoding="utf-8")

    def fake_wgdi(self, stage, conf, workdir, log_path, extra=None):
        assert "--remove-tandem" not in (extra or [])
        prefix = "Ath_vs_Osa"
        if stage == "-d":
            (workdir / f"{prefix}.png").write_bytes(PNG_MAGIC + b"\0" * 12000)
        elif stage == "-icl":
            (workdir / f"{prefix}.icl.part").write_text(
                "# Alignment 1: score=100 pvalue=0.01 N=1 1&1 plus\nAth1g0001 1 Osa1g0001 1 1\n",
                encoding="utf-8",
            )
        elif stage == "-bi":
            (workdir / f"{prefix}.bi.csv").write_text(
                "id,chr1,start1,end1,chr2,start2,end2,length,pvalue,ks_median,ks_average\n"
                "1,1,1,1,1,1,1,5,0.01,0.2,0.2\n",
                encoding="utf-8",
            )
        elif stage == "-c":
            (workdir / f"{prefix}.bi.c.csv").write_text("id,chr1\n1,1\n", encoding="utf-8")
        elif stage in {"-bk", "-kp", "-pf"}:
            ext = {"-bk": "bk.png", "-kp": "kp.png", "-pf": "pf.png"}[stage]
            (workdir / f"{prefix}.{ext}").write_bytes(PNG_MAGIC + b"\1" * 12000)
        return 0

    def fake_shards(self, prefix, folder, blocks, total_pairs):
        (folder / f"{prefix}.ks").write_text(KS_HEADER + KS_BODY, encoding="utf-8")
        return 1

    monkeypatch.setattr(wgdi_run.Runner, "ensure_pair_blast", fake_ensure_pair_blast)
    monkeypatch.setattr(wgdi_run.Runner, "wgdi", fake_wgdi)
    monkeypatch.setattr(wgdi_run.Runner, "run_ks_shards", fake_shards)

    rc = wgdi_run.main(
        [
            "--data-root",
            str(data_root),
            "--output-dir",
            str(out_dir),
            "--pair",
            "Ath:Osa",
            "--stage",
            "all",
            "--workers",
            "1",
        ]
    )
    assert rc == 0
    pair_pub = out_dir / "pairs" / "Ath_vs_Osa"
    problems = wgdi_integrity.check_comparison_outputs(
        pair_pub, "Ath_vs_Osa", inter_species=True
    )
    assert problems == []
    assert (pair_pub / "Ath_vs_Osa.ks_summary.tsv").is_file()

    # Check pair wgdi.conf sets tandem = true and uses concatenated FASTAs
    conf_text = (out_dir / "_work" / "pairs" / "Ath_vs_Osa" / "wgdi.conf").read_text(
        encoding="utf-8"
    )
    assert "tandem = true" in conf_text
    assert "cds_file = Ath_vs_Osa.cds" in conf_text
    assert "pep_file = Ath_vs_Osa.pep" in conf_text


def test_concat_fasta_disjoint_rejects_duplicate_ids(tmp_path: Path) -> None:
    a = tmp_path / "A.pep"
    b = tmp_path / "B.pep"
    a.write_text(">gene1\nMA\n", encoding="utf-8")
    b.write_text(">gene1\nMK\n", encoding="utf-8")
    with pytest.raises(RuntimeError, match="重名序列 ID"):
        wgdi_run._concat_fasta_disjoint(a, b, tmp_path / "A_vs_B.pep", "A", "B")


def test_batch_driver_imports_without_openpyxl_or_lab_root(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    from pgci_preprocess import batch_driver

    monkeypatch.setattr(batch_driver, "RAW_ROOT", None)
    monkeypatch.setitem(sys.modules, "openpyxl", None)
    reloaded = importlib.reload(batch_driver)
    assert isinstance(reloaded.DIRECTORIES, dict)


def test_doctor_env_only_does_not_require_bash_and_checks_pandas2(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    class _FakePandas2:
        __version__ = "2.3.3"

    monkeypatch.setattr("pgci_preprocess.wgdi_run.resolve_python", lambda: Path(sys.executable))
    monkeypatch.setitem(sys.modules, "pandas", _FakePandas2())
    monkeypatch.setattr("pgci_preprocess.doctor.shutil.which", lambda name: f"/usr/bin/{name}" if name != "bash" else None)
    monkeypatch.setattr(
        "pgci_preprocess.doctor.subprocess.run",
        lambda *args, **kwargs: subprocess.CompletedProcess(args[0], 0, stdout="wgdi 0.75\n", stderr=""),
    )
    report = run_doctor(tmp_path / "nonexistent", workflow="full", env_only=True)
    check_names = {item["name"]: item["status"] for item in report["checks"]}
    assert "bash" not in check_names
    assert check_names["project_root"] == "PASS"
    assert check_names["pandas_2x"] == "PASS"
    assert report["counts"]["FAIL"] == 0

    # Simulate pandas 3.0 -> must FAIL pandas_2x
    class _FakePandas:
        __version__ = "3.0.1"

    monkeypatch.setitem(sys.modules, "pandas", _FakePandas())
    report_pd3 = run_doctor(tmp_path / "nonexistent", workflow="full", env_only=True)
    pd3_checks = {item["name"]: item["status"] for item in report_pd3["checks"]}
    assert pd3_checks["pandas_2x"] == "FAIL"


def test_wgdi_compat_ks_align_uses_shell_false_for_spaced_paths(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    pytest.importorskip("wgdi")
    from pgci_preprocess import wgdi_compat

    spaced = tmp_path / "dir with spaces"
    spaced.mkdir()
    pep = spaced / "pair.pep"
    out = spaced / "pair.aln"
    pep.write_text(">g1\nMA\n", encoding="utf-8")

    class _Dummy:
        align_software = "muscle"
        muscle_path = str(spaced / "muscle.exe")
        mafft_path = str(spaced / "mafft")
        pair_pep_file = str(pep)
        prot_align_file = str(out)

    recorded: list[tuple[object, dict[str, object]]] = []

    def fake_run(cmd, **kwargs):
        recorded.append((cmd, kwargs))
        out.write_text(">g1\nMA\n", encoding="utf-8")
        return subprocess.CompletedProcess(cmd, 0)

    monkeypatch.setattr("pgci_preprocess.wgdi_compat.subprocess.run", fake_run)
    assert wgdi_compat.ks_align(_Dummy()) is True
    cmd, kwargs = recorded[0]
    assert isinstance(cmd, list)
    assert kwargs.get("shell", False) is False
    assert cmd[0] == str(spaced / "muscle.exe")


def test_icl_and_ks_always_generate_both_raw_and_cleaned_icl(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """Running --stage icl or --stage ks must publish BOTH .icl.raw and .icl.tf."""
    data_root = tmp_path / "bundles"
    _make_bundle(data_root, "Ath")
    out_dir = tmp_path / "wgd_out"

    monkeypatch.setattr(wgdi_run, "_resolve_diamond", lambda: Path(sys.executable))
    monkeypatch.setattr(wgdi_run, "_resolve_perl_bin", lambda: None)
    monkeypatch.setattr(wgdi_run, "resolve_python", lambda: Path(sys.executable))

    def fake_ensure_blast(self, code, folder):
        (folder / f"{code}.blast").write_text("Ath1g0001\tAth1g0001\t100\n", encoding="utf-8")

    def fake_wgdi(self, stage, conf, workdir, log_path, extra=None):
        code = "Ath"
        if stage == "-icl":
            if conf.name == "wgdi_raw_icl.conf":
                (workdir / f"{code}.icl.raw.part").write_text(
                    "# Alignment 1: score=100 pvalue=0.01 N=1 1&1 plus\nAth1g0001 1 Ath1g0001 2 1\n",
                    encoding="utf-8",
                )
            else:
                (workdir / f"{code}.icl.part").write_text(
                    "# Alignment 1: score=100 pvalue=0.01 N=1 1&1 plus\nAth1g0001 1 Ath1g0001 300 1\n",
                    encoding="utf-8",
                )
        elif stage == "-bi":
            (workdir / f"{code}.bi.csv").write_text(
                "id,chr1,start1,end1,chr2,start2,end2,length,pvalue,ks_median,ks_average\n"
                "1,1,1,1,1,300,300,5,0.01,0.2,0.2\n",
                encoding="utf-8",
            )
        elif stage == "-c":
            (workdir / f"{code}.bi.c.csv").write_text("id,chr1\n1,1\n", encoding="utf-8")
        elif stage in {"-d", "-bk", "-kp", "-pf"}:
            suffix = {"-d": "png", "-bk": "bk.png", "-kp": "kp.png", "-pf": "pf.png"}[stage]
            (workdir / f"{code}.{suffix}").write_bytes(PNG_MAGIC + b"\1" * 12000)
        return 0

    def fake_shards(self, code, folder, blocks, total_pairs):
        (folder / f"{code}.ks").write_text(KS_HEADER + KS_BODY, encoding="utf-8")
        return 1

    monkeypatch.setattr(wgdi_run.Runner, "ensure_blast", fake_ensure_blast)
    monkeypatch.setattr(wgdi_run.Runner, "wgdi", fake_wgdi)
    monkeypatch.setattr(wgdi_run.Runner, "run_ks_shards", fake_shards)

    # First check --stage icl alone produces both .icl.raw and .icl.tf
    assert (
        wgdi_run.main(
            [
                "--data-root", str(data_root),
                "--output-dir", str(out_dir),
                "--stage", "icl",
                "--workers", "1",
            ]
        )
        == 0
    )
    pub = out_dir / "Ath"
    assert (pub / "Ath.icl.raw").is_file()
    assert (pub / "Ath.icl.tf").is_file()

    # Next check --stage ks with --force produces full 11-file set and wires bi.tf.csv everywhere
    assert (
        wgdi_run.main(
            [
                "--data-root", str(data_root),
                "--output-dir", str(out_dir),
                "--stage", "ks",
                "--force",
                "--workers", "1",
            ]
        )
        == 0
    )
    assert (pub / "Ath.icl.raw").is_file()
    assert (pub / "Ath.icl.tf").is_file()
    conf_text = (out_dir / "_work" / "Ath" / "wgdi.conf").read_text(encoding="utf-8")
    assert "blast = Ath.blast.tf" in conf_text
    assert "pairs_file = Ath.icl.tf" in conf_text
    assert "collinearity = Ath.icl.tf" in conf_text
    assert conf_text.count("blockinfo = Ath.bi.tf.csv") == 4


def test_doctor_checks_muscle_v5_and_rejects_muscle_v3(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    class _FakePandas2:
        __version__ = "2.3.3"

    monkeypatch.setattr("pgci_preprocess.wgdi_run.resolve_python", lambda: Path(sys.executable))
    monkeypatch.setitem(sys.modules, "pandas", _FakePandas2())
    monkeypatch.setattr("pgci_preprocess.doctor.shutil.which", lambda name: f"/usr/bin/{name}")

    def _run_v5(cmd, **kwargs):
        if "-version" in cmd:
            return subprocess.CompletedProcess(cmd, 0, stdout="muscle 5.3.win64 [d9725ac]\n", stderr="")
        return subprocess.CompletedProcess(cmd, 0, stdout="wgdi 0.75\n", stderr="")

    monkeypatch.setattr("pgci_preprocess.doctor.subprocess.run", _run_v5)
    report_v5 = run_doctor(tmp_path / "nonexistent", workflow="full", env_only=True)
    checks_v5 = {item["name"]: item for item in report_v5["checks"]}
    assert checks_v5["muscle_v5"]["status"] == "PASS"

    def _run_v3(cmd, **kwargs):
        if "-version" in cmd:
            return subprocess.CompletedProcess(cmd, 0, stdout="MUSCLE v3.8.31 by Robert C. Edgar\n", stderr="")
        return subprocess.CompletedProcess(cmd, 0, stdout="wgdi 0.75\n", stderr="")

    monkeypatch.setattr("pgci_preprocess.doctor.subprocess.run", _run_v3)
    report_v3 = run_doctor(tmp_path / "nonexistent", workflow="full", env_only=True)
    checks_v3 = {item["name"]: item for item in report_v3["checks"]}
    assert checks_v3["muscle_v5"]["status"] == "FAIL"
    assert "muscle>=5" in checks_v3["muscle_v5"]["detail"]
