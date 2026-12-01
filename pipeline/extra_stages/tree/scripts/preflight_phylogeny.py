from __future__ import annotations

import argparse
import json
import os
import re
import subprocess
import sys
from collections import Counter
from pathlib import Path


def find_workspace(start: Path) -> Path:
    for parent in (start, *start.parents):
        if (parent / "00_START_HERE").is_dir() and (parent / "02_PREPROCESS").is_dir():
            return parent
    return Path(r"D:\lab-task")


SCRIPT_DIR = Path(__file__).resolve().parent
DEFAULT_WORKSPACE = find_workspace(SCRIPT_DIR)
sys.path.insert(0, str(DEFAULT_WORKSPACE / "00_START_HERE" / "scripts"))

from preflight_common import (  # noqa: E402
    markdown_report,
    raise_if_strict,
    read_species_metadata,
    read_tsv,
    save_json,
    write_tsv,
)


SHOW_ID_RE = re.compile(r"^s\d+$")
def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description=(
            "Stage 5 preflight: validate a curated ortholog alignment, taxa manifest, "
            "MAFFT and IQ-TREE. This script does not launch tree construction."
        )
    )
    parser.add_argument("--workspace", type=Path, default=DEFAULT_WORKSPACE)
    parser.add_argument("--alignment", type=Path, help="Curated, aligned protein FASTA.")
    parser.add_argument(
        "--needs-alignment",
        action="store_true",
        help="The FASTA contains unaligned curated orthologs; plan MAFFT before IQ-TREE.",
    )
    parser.add_argument("--taxa", type=Path, help="Optional taxa manifest TSV.")
    parser.add_argument("--output", type=Path, help="Output directory.")
    parser.add_argument("--mafft", type=Path, help="Override MAFFT executable.")
    parser.add_argument("--iqtree", type=Path, help="Override IQ-TREE executable.")
    parser.add_argument("--min-taxa", type=int, default=4)
    parser.add_argument("--strict", action="store_true", help="Return 2 unless status is READY.")
    return parser.parse_args()


def first_existing(directory: Path, names: list[str]) -> Path:
    for name in names:
        candidate = directory / name
        if candidate.is_file():
            return candidate
    return directory / names[0]


def fasta_stats(path: Path) -> dict:
    ids: list[str] = []
    current_length = 0
    lengths: list[int] = []
    total_residues = 0
    malformed_before_header = False
    try:
        with path.open(encoding="utf-8-sig", errors="replace") as handle:
            for line in handle:
                line = line.rstrip("\r\n")
                if not line:
                    continue
                if line.startswith(">"):
                    if ids:
                        lengths.append(current_length)
                    identifier = line[1:].strip().split()[0] if line[1:].strip() else ""
                    ids.append(identifier)
                    current_length = 0
                elif not ids:
                    malformed_before_header = True
                else:
                    current_length += len(line.strip())
                    total_residues += len(line.strip())
            if ids:
                lengths.append(current_length)
    except OSError as exc:
        return {
            "readable": False,
            "error": f"{type(exc).__name__}: {exc}",
            "records": 0,
            "duplicates": [],
            "lengths": [],
        }

    counts = Counter(ids)
    return {
        "readable": True,
        "records": len(ids),
        "duplicates": sorted(key for key, count in counts.items() if count > 1)[:20],
        "lengths": lengths,
        "total_residues": total_residues,
        "malformed_before_header": malformed_before_header,
        "ids": ids,
    }


def resolve_tool(explicit: Path | None, env_name: str, fallback: Path) -> Path:
    if explicit:
        return explicit
    env_value = os.environ.get(env_name, "").strip()
    return Path(env_value) if env_value else fallback


def run_tool_version(command: Path, *args: str) -> dict:
    if not command.is_file():
        return {
            "path": str(command),
            "available": False,
            "version": "",
            "error": "file not found",
        }
    invocation = ["cmd", "/c", str(command), *args] if command.suffix.lower() in {".bat", ".cmd"} else [str(command), *args]
    try:
        result = subprocess.run(
            invocation,
            capture_output=True,
            text=True,
            encoding="utf-8",
            errors="replace",
            timeout=30,
            check=False,
        )
        output = "\n".join(part for part in (result.stdout, result.stderr) if part).strip()
        lines = [line.strip() for line in output.splitlines() if line.strip()]
        version = ""
        for line in lines:
            if re.search(r"(MAFFT|IQ-TREE|version)", line, re.IGNORECASE):
                version = line
                break
        return {
            "path": str(command),
            "available": result.returncode == 0,
            "version": version or (lines[0] if lines else ""),
            "returncode": result.returncode,
            "error": "" if result.returncode == 0 else f"exit code {result.returncode}",
        }
    except Exception as exc:  # noqa: BLE001
        return {
            "path": str(command),
            "available": False,
            "version": "",
            "error": f"{type(exc).__name__}: {exc}",
        }


def check(status: str, name: str, detail: str) -> dict:
    return {"status": status, "name": name, "detail": detail}


def ps_quote(value: Path | str) -> str:
    return "'" + str(value).replace("'", "''") + "'"


def main() -> int:
    args = parse_args()
    workspace = args.workspace.resolve()
    output_dir = (args.output or workspace / "05_TREE" / "results").resolve()
    output_dir.mkdir(parents=True, exist_ok=True)

    resources = workspace / "01_DATA_DOWNLOAD" / "resources"
    analysis_root = (
        workspace
        / "02_PREPROCESS"
        / "wgdi_pipeline"
        / "plant-genome-resources"
        / "analysis_v2"
    )
    metadata = read_species_metadata(resources)

    inventory: list[dict] = []
    if analysis_root.is_dir():
        for bundle_dir in sorted(analysis_root.iterdir(), key=lambda item: item.name):
            if not bundle_dir.is_dir() or not SHOW_ID_RE.fullmatch(bundle_dir.name):
                continue
            show_id = bundle_dir.name
            pep = first_existing(bundle_dir, [f"{show_id}.pep", f"{show_id}.pep.fa", f"{show_id}.all.pep.fa"])
            cds = first_existing(bundle_dir, [f"{show_id}.cds", f"{show_id}.all.cds.fa"])
            gff = first_existing(bundle_dir, [f"{show_id}.new.gff", f"{show_id}.all.gff"])
            lens = first_existing(bundle_dir, [f"{show_id}.lens", f"{show_id}.all.lens"])
            required = [pep, cds, gff, lens]
            file_bundle_complete = all(path.is_file() and path.stat().st_size > 0 for path in required)
            qc_path = bundle_dir / f"{show_id}.qc.json"
            qc_status = ""
            wgdi_ready = ""
            selected_genes: int | str = ""
            total_genes: int | str = ""
            selection_ratio: float | str = ""
            selected_sequences: int | str = ""
            if qc_path.is_file():
                try:
                    qc_payload = json.loads(qc_path.read_text(encoding="utf-8"))
                    qc_status = str(qc_payload.get("status", ""))
                    selection = qc_payload.get("sequence_selection", {})
                    wgdi_ready = str(selection.get("wgdi_ready", ""))
                    selected_genes = selection.get("selected_genes", "")
                    total_genes = selection.get("total_genes", "")
                    selection_ratio = selection.get("ratio", "")
                    selected_sequences = qc_payload.get("wgdi_bundle", {}).get("n_sequences", "")
                except (OSError, json.JSONDecodeError, AttributeError):
                    qc_status = "UNREADABLE"
            qc_usable = qc_status.upper() == "OK" and wgdi_ready.casefold() == "yes"
            usable_for_tree = file_bundle_complete and qc_usable
            if file_bundle_complete and qc_usable:
                bundle_status = "READY"
            elif file_bundle_complete and qc_status and wgdi_ready:
                bundle_status = "NOT_READY_QC"
            elif file_bundle_complete:
                bundle_status = "QC_MISSING"
            else:
                bundle_status = "PARTIAL"
            pep_stat = fasta_stats(pep) if pep.is_file() and pep.stat().st_size > 0 else {}
            species = metadata.get(show_id, {})
            inventory.append(
                {
                    "show_id": show_id,
                    "Code": species.get("Code", ""),
                    "Species": species.get("Species", ""),
                    "Order": species.get("Order", ""),
                    "Family": species.get("Family", ""),
                    "bundle_status": bundle_status,
                    "file_bundle_complete": file_bundle_complete,
                    "qc_path": str(qc_path) if qc_path.is_file() else "",
                    "qc_status": qc_status,
                    "wgdi_ready": wgdi_ready,
                    "selected_genes": selected_genes,
                    "total_genes": total_genes,
                    "selection_ratio": selection_ratio,
                    "selected_sequences": selected_sequences,
                    "usable_for_tree": usable_for_tree,
                    "bundle_dir": str(bundle_dir),
                    "pep_path": str(pep) if pep.is_file() else "",
                    "pep_bytes": pep.stat().st_size if pep.is_file() else 0,
                    "pep_records": pep_stat.get("records", 0),
                    "cds_bytes": cds.stat().st_size if cds.is_file() else 0,
                    "gff_bytes": gff.stat().st_size if gff.is_file() else 0,
                    "lens_bytes": lens.stat().st_size if lens.is_file() else 0,
                    "missing_roles": ",".join(
                        role
                        for role, path in zip(("pep", "cds", "gff", "lens"), required)
                        if not path.is_file() or path.stat().st_size == 0
                    ),
                }
            )

    inventory_path = output_dir / "tree_input_inventory.tsv"
    write_tsv(
        inventory_path,
        [
            "show_id",
            "Code",
            "Species",
            "Order",
            "Family",
            "bundle_status",
            "file_bundle_complete",
            "qc_path",
            "qc_status",
            "wgdi_ready",
            "selected_genes",
            "total_genes",
            "selection_ratio",
            "selected_sequences",
            "usable_for_tree",
            "bundle_dir",
            "pep_path",
            "pep_bytes",
            "pep_records",
            "cds_bytes",
            "gff_bytes",
            "lens_bytes",
            "missing_roles",
        ],
        inventory,
    )

    checks: list[dict] = []
    notes: list[str] = [
        "第 5 阶段仅接受经过科学筛选的单拷贝/低拷贝直系同源比对；不得把全部 PEP 或 DIAMOND 命中直接拼接建树。",
        "文件四件套存在仅代表 FILE_COMPLETE；只有 QC status=OK 且 sequence_selection.wgdi_ready=yes 的物种才标记为可用于后续分析。",
        "默认只生成运行计划，不启动 MAFFT 或 IQ-TREE。",
        "“宜粗不宜细”：首轮树用于背景核对，最终分支和 WGD 节点仍需回到证据人工确认。",
    ]

    file_complete_bundles = sum(row["file_bundle_complete"] for row in inventory)
    usable_bundles = sum(row["usable_for_tree"] for row in inventory)
    not_ready_bundles = file_complete_bundles - usable_bundles
    partial_bundles = len(inventory) - file_complete_bundles
    checks.append(
        check(
            "PASS" if usable_bundles else "WARN",
            "standardized_bundles",
            f"USABLE={usable_bundles}; FILE_COMPLETE_BUT_NOT_READY={not_ready_bundles}; PARTIAL={partial_bundles}",
        )
    )

    alignment = args.alignment.resolve() if args.alignment else None
    alignment_stat: dict = {}
    taxa_rows: list[dict[str, str]] = []
    fatal = False

    if alignment is None:
        checks.append(check("WARN", "curated_alignment", "未提供 --alignment；等待人工准备直系同源比对。"))
    elif not alignment.is_file() or alignment.stat().st_size == 0:
        checks.append(check("FAIL", "curated_alignment", f"文件不存在或为空：{alignment}"))
        fatal = True
    else:
        alignment_stat = fasta_stats(alignment)
        alignment_ids = alignment_stat.get("ids", [])
        if not alignment_stat.get("readable"):
            checks.append(check("FAIL", "curated_alignment", alignment_stat.get("error", "无法读取")))
            fatal = True
        elif len(alignment_ids) < args.min_taxa:
            checks.append(
                check(
                    "FAIL",
                    "curated_alignment",
                    f"仅 {len(alignment_ids)} 个序列；至少需要 {args.min_taxa} 个。",
                )
            )
            fatal = True
        elif alignment_stat["duplicates"]:
            checks.append(
                check(
                    "FAIL",
                    "curated_alignment",
                    "重复 FASTA ID：" + ", ".join(alignment_stat["duplicates"]),
                )
            )
            fatal = True
        elif len(set(alignment_stat["lengths"])) != 1 and not args.needs_alignment:
            checks.append(
                check(
                    "FAIL",
                    "curated_alignment",
                    "序列长度不一致。若这是待比对 FASTA，请加 --needs-alignment："
                    + ", ".join(map(str, sorted(set(alignment_stat["lengths"])))),
                )
            )
            fatal = True
        elif args.needs_alignment:
            checks.append(
                check(
                    "PASS",
                    "curated_alignment",
                    f"{len(alignment_ids)} 条待比对序列；长度范围 "
                    f"{min(alignment_stat['lengths'])}–{max(alignment_stat['lengths'])} aa。",
                )
            )
        else:
            checks.append(
                check(
                    "PASS",
                    "curated_alignment",
                    f"{len(alignment_ids)} 条序列；比对长度 {alignment_stat['lengths'][0]} aa。",
                )
            )

    alignment_ids_set = set(alignment_stat.get("ids", []))
    if args.taxa:
        taxa_path = args.taxa.resolve()
        if not taxa_path.is_file():
            checks.append(check("FAIL", "taxa_manifest", f"文件不存在：{taxa_path}"))
            fatal = True
        else:
            try:
                taxa_rows = read_tsv(taxa_path)
            except Exception as exc:  # noqa: BLE001
                checks.append(check("FAIL", "taxa_manifest", f"无法读取 TSV：{type(exc).__name__}: {exc}"))
                fatal = True
            else:
                required_columns = {"show_id", "Species", "fasta_id"}
                missing_columns = sorted(required_columns - set(taxa_rows[0].keys() if taxa_rows else []))
                if missing_columns:
                    checks.append(check("FAIL", "taxa_manifest", "缺少列：" + ", ".join(missing_columns)))
                    fatal = True
                elif not taxa_rows:
                    checks.append(check("FAIL", "taxa_manifest", "清单没有数据行。"))
                    fatal = True
                else:
                    manifest_ids = [row.get("fasta_id", "").strip() for row in taxa_rows]
                    duplicate_manifest_ids = [key for key, value in Counter(manifest_ids).items() if value > 1]
                    missing_in_alignment = sorted(set(manifest_ids) - alignment_ids_set)
                    missing_in_manifest = sorted(alignment_ids_set - set(manifest_ids))
                    if duplicate_manifest_ids:
                        checks.append(
                            check("FAIL", "taxa_manifest", "重复 fasta_id：" + ", ".join(duplicate_manifest_ids))
                        )
                        fatal = True
                    elif alignment and (missing_in_alignment or missing_in_manifest):
                        detail = (
                            f"清单不在比对中={missing_in_alignment[:10]}; "
                            f"比对不在清单中={missing_in_manifest[:10]}"
                        )
                        checks.append(check("FAIL", "taxa_manifest", detail))
                        fatal = True
                    else:
                        checks.append(
                            check("PASS", "taxa_manifest", f"{len(taxa_rows)} 个 taxa 与比对 ID 一致。")
                        )
    else:
        checks.append(check("WARN", "taxa_manifest", "未提供 --taxa；外部树与项目 show_id 的映射尚未固化。"))

    mafft = resolve_tool(
        args.mafft,
        "PGCI_MAFFT",
        Path(r"D:\ProgramFiles\bioinfo\mafft-7.526\mafft-win\mafft.bat"),
    )
    iqtree = resolve_tool(
        args.iqtree,
        "PGCI_IQTREE",
        Path(r"D:\ProgramFiles\bioinfo\iqtree-3.1.4\iqtree-3.1.4-Windows\bin\iqtree3.exe"),
    )
    mafft_info = run_tool_version(mafft, "--version")
    iqtree_info = run_tool_version(iqtree, "--version")
    checks.append(
        check(
            "PASS" if mafft_info["available"] else "FAIL",
            "mafft",
            f"{mafft}; {mafft_info.get('version') or mafft_info.get('error', '')}",
        )
    )
    checks.append(
        check(
            "PASS" if iqtree_info["available"] else "FAIL",
            "iqtree",
            f"{iqtree}; {iqtree_info.get('version') or iqtree_info.get('error', '')}",
        )
    )
    if not mafft_info["available"] or not iqtree_info["available"]:
        fatal = True

    run_plan: list[dict] = []
    mafft_script = workspace / "05_TREE" / "scripts" / "Run-Mafft.ps1"
    iqtree_script = workspace / "05_TREE" / "scripts" / "Run-Iqtree.ps1"
    mafft_output = output_dir / "curated_alignment.mafft.fa"
    tree_prefix = output_dir / "species_tree"

    if alignment and not fatal:
        mafft_command = (
            f"powershell -NoProfile -ExecutionPolicy Bypass -File {ps_quote(mafft_script)} "
            f"-InputPath {ps_quote(alignment)} -OutputPath {ps_quote(mafft_output)}"
        )
        run_plan.append(
            {
                "step": "1_MAFFT",
                "status": "PLANNED" if args.needs_alignment else "NOT_NEEDED",
                "command": mafft_command,
                "depends_on": "curated_alignment",
                "output": str(mafft_output),
                "note": (
                    "输入声明为待比对序列，先执行 MAFFT。"
                    if args.needs_alignment
                    else "输入已具备等长比对；保留可选命令供人工检查，默认不重复比对。"
                ),
            }
        )
        iqtree_input = mafft_output if args.needs_alignment else alignment
        iqtree_command = (
            f"powershell -NoProfile -ExecutionPolicy Bypass -File {ps_quote(iqtree_script)} "
            f"-AlignmentPath {ps_quote(iqtree_input)} "
            f"-m MFP -B 1000 -T AUTO --prefix {ps_quote(tree_prefix)}"
        )
        run_plan.append(
            {
                "step": "2_IQTREE",
                "status": "PLANNED",
                "command": iqtree_command,
                "depends_on": "1_MAFFT" if args.needs_alignment else "curated_alignment",
                "output": str(tree_prefix) + ".treefile",
                "note": "MFP/B=1000 是项目建议参数；正式运行前仍应确认模型、比对方向和位点选择策略。",
            }
        )
    else:
        for step, dependency, note in (
            ("1_MAFFT", "curated_alignment", "等待人工准备并确认直系同源蛋白输入。"),
            ("2_IQTREE", "1_MAFFT", "等待上一步完成。"),
        ):
            run_plan.append(
                {
                    "step": step,
                    "status": "WAITING_INPUT",
                    "command": "",
                    "depends_on": dependency,
                    "output": "",
                    "note": note,
                }
            )

    run_plan_path = output_dir / "tree_run_plan.tsv"
    write_tsv(run_plan_path, ["step", "status", "command", "depends_on", "output", "note"], run_plan)

    if fatal:
        status = "INVALID"
    elif alignment is None:
        status = "WAITING_INPUT"
    else:
        status = "READY"

    if status == "WAITING_INPUT":
        notes.append("提供 --alignment（以及建议的 --taxa）后重新运行；也可把文件放在固定输入目录后由总入口传参。")
    if status == "READY":
        notes.append("预检就绪不等于系统树结论可靠；生成树后仍须与外部物种树和 WGD 文献人工比对。")

    outputs = [inventory_path, run_plan_path, output_dir / "tree_preflight.md", output_dir / "tree_preflight.json"]
    report = markdown_report("第 5 阶段预执行检查：系统发育树输入", status, checks, outputs, notes)
    report_path = output_dir / "tree_preflight.md"
    report_path.write_text(report, encoding="utf-8")

    payload = {
        "stage": 5,
        "status": status,
        "workspace": str(workspace),
        "analysis_root": str(analysis_root),
        "inventory": {
            "usable_bundles": usable_bundles,
            "file_complete_bundles": file_complete_bundles,
            "file_complete_but_not_ready": not_ready_bundles,
            "partial_bundles": partial_bundles,
        },
        "alignment": {
            "path": str(alignment) if alignment else "",
            "records": alignment_stat.get("records", 0),
            "lengths": sorted(set(alignment_stat.get("lengths", []))),
            "needs_alignment": args.needs_alignment,
        },
        "taxa_manifest": {
            "path": str(args.taxa.resolve()) if args.taxa else "",
            "rows": len(taxa_rows),
        },
        "tools": {"mafft": mafft_info, "iqtree": iqtree_info},
        "checks": checks,
        "notes": notes,
        "outputs": [str(path) for path in outputs],
    }
    json_path = output_dir / "tree_preflight.json"
    save_json(json_path, payload)
    print(json.dumps({"stage": 5, "status": status, "report": str(report_path)}, ensure_ascii=False))
    raise_if_strict(args.strict, status)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
