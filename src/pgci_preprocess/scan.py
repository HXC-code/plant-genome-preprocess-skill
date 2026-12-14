"""数据发现与选择层：扫描外层目录 → 按条件筛选 → 落盘选择清单。

目录契约（与 ``02_processed_data`` 的目级布局一致）::

    <数据根>/<中文目>_<拉丁目>/<缩写>/<缩写>.{pep,cds,new.gff,lens}

``--data-root`` 可以指到任意一层：数据根（扫全部目）、单个目目录
（如 ``02_processed_data/豆目_Fabales``，扫其下物种）、或旧的扁平布局。
四件套不齐的物种跳过并说明原因；scaffold/contig 级物种默认按资源清单排除。

选择清单 TSV 是执行契约：``run --manifest selection.tsv`` 按清单跑；
将来种间比较模式从同一份清单挑物种配对，发现层零改动复用。
"""

from __future__ import annotations

import argparse
import csv
import json
import sys
from pathlib import Path

SUFFIXES = (".pep", ".cds", ".new.gff", ".lens")

_PKG_DIR = Path(__file__).resolve().parent
_CODE_ROOT = _PKG_DIR.parent.parent          # code/ or flat repo root
_PIPELINE_ROOT = _CODE_ROOT.parent           # pipeline/
DEFAULT_ABBREV = _CODE_ROOT / "resources" / "species_abbreviations.tsv"
DEFAULT_SCAFFOLD_EXCLUDED = (
    _CODE_ROOT / "resources" / "wgdi_scaffold_excluded.tsv"
    if (_CODE_ROOT / "resources" / "wgdi_scaffold_excluded.tsv").is_file()
    else _PIPELINE_ROOT / "resources" / "wgdi_scaffold_excluded.tsv"
)

MANIFEST_FIELDS = ("code", "order_dir", "latin", "bundle", "pep", "cds", "gff", "lens")


def load_latin(abbrev_table: Path = DEFAULT_ABBREV) -> dict[str, str]:
    """缩写 -> 完整拉丁名，只用于图上标签；查不到就退回缩写。"""
    latin: dict[str, str] = {}
    if not abbrev_table.is_file():
        return latin
    with abbrev_table.open(encoding="utf-8") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            code = (row.get("abbreviation") or "").strip()
            name = (row.get("latin_name") or "").strip()
            if code and name:
                latin[code] = name
    return latin


def load_scaffold_exclusions(path: Path = DEFAULT_SCAFFOLD_EXCLUDED) -> dict[str, str]:
    """scaffold/contig 级物种 -> 原因。清单由资源表维护。"""
    excluded: dict[str, str] = {}
    if not path.is_file():
        return excluded
    with path.open(encoding="utf-8") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            code = (row.get("code") or "").strip()
            if code:
                excluded[code] = (row.get("assembly_level") or "").strip()
    return excluded


def _is_inside_lab_tree(path: Path) -> bool:
    """Return True when ``path`` sits inside a lab workspace (``01_data`` + ``02_processed_data``)."""
    resolved = path.resolve()
    for candidate in (resolved, *resolved.parents):
        if (candidate / "01_data").is_dir() and (candidate / "02_processed_data").is_dir():
            return True
    return False


def _is_bundle_dir(directory: Path) -> bool:
    """Return True when ``directory`` directly holds a non-empty 4-file WGDI bundle."""
    code = directory.name
    return all(
        (directory / f"{code}{suffix}").is_file()
        and (directory / f"{code}{suffix}").stat().st_size > 0
        for suffix in SUFFIXES
    )


def discover_species(data_root: Path, latin: dict[str, str] | None = None) -> list[dict[str, str]]:
    """扫描数据目录，返回四件套齐全的物种（含绝对路径）。

    兼容四种布局：单个物种 bundle 目录、目级数据根、单个目目录、旧扁平布局。
    缺件套的物种打印原因并跳过。
    """
    latin = latin if latin is not None else load_latin()
    species: list[dict[str, str]] = []
    seen: set[str] = set()

    def add(bundle: Path, order_dir: str) -> None:
        code = bundle.name
        if code in seen:
            return
        missing = [
            suffix
            for suffix in SUFFIXES
            if not (bundle / f"{code}{suffix}").is_file()
            or (bundle / f"{code}{suffix}").stat().st_size == 0
        ]
        if missing:
            print(f"跳过 {order_dir}/{code}：缺少 {','.join(missing)}", file=sys.stderr)
            return
        seen.add(code)
        species.append(
            {
                "code": code,
                "order_dir": order_dir,
                "latin": latin.get(code, code),
                "bundle": str(bundle),
            }
        )

    if not data_root.is_dir():
        raise SystemExit(f"数据目录不存在：{data_root}")

    if _is_bundle_dir(data_root):
        parent = data_root.parent
        order = parent.name if "_" in parent.name else ""
        add(data_root, order)
        return species

    entries = [
        entry for entry in sorted(data_root.iterdir())
        if entry.is_dir() and not entry.name.startswith(".")
    ]
    has_orders = any(
        "_" in entry.name and any(child.is_dir() for child in entry.iterdir())
        for entry in entries
    )
    if has_orders:
        for entry in entries:
            if "_" in entry.name:  # <中文目>_<拉丁目>
                for bundle in sorted(entry.iterdir()):
                    if bundle.is_dir() and not bundle.name.startswith("."):
                        add(bundle, entry.name)
            else:  # 旧的扁平布局
                add(entry, entry.name)
    else:
        # 根本身就是目目录（或旧扁平根）：子目录直接是物种。
        order = data_root.name if "_" in data_root.name else ""
        for bundle in entries:
            add(bundle, order or bundle.name)

    species.sort(key=lambda item: (item["order_dir"], item["code"]))
    return species


def apply_filters(
    species: list[dict[str, str]],
    codes: str = "",
    orders: str = "",
    limit: int = 0,
    include_scaffolds: bool = False,
    scaffold_list: Path | None = DEFAULT_SCAFFOLD_EXCLUDED,
) -> list[dict[str, str]]:
    """按人为条件筛选：缩写、目、数量上限、scaffold 排除清单。"""
    if not include_scaffolds and scaffold_list is not None:
        excluded = load_scaffold_exclusions(scaffold_list)
        dropped = [item for item in species if item["code"] in excluded]
        species = [item for item in species if item["code"] not in excluded]
        if dropped:
            print(
                f"按 scaffold 清单排除 {len(dropped)} 个物种："
                + ",".join(item["code"] for item in dropped),
                file=sys.stderr,
            )
    if codes:
        wanted = {part.strip() for part in codes.split(",") if part.strip()}
        species = [item for item in species if item["code"] in wanted]
    if orders:
        wanted_orders = {part.strip() for part in orders.split(",") if part.strip()}
        species = [item for item in species if item["order_dir"] in wanted_orders]
    if limit:
        species = species[:limit]
    return species


def write_manifest(species: list[dict[str, str]], destination: Path) -> None:
    """落盘选择清单：每物种一行，含四件套绝对路径。"""
    destination.parent.mkdir(parents=True, exist_ok=True)
    with destination.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=MANIFEST_FIELDS, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        for item in species:
            bundle = Path(item["bundle"])
            code = item["code"]
            writer.writerow(
                {
                    "code": code,
                    "order_dir": item["order_dir"],
                    "latin": item["latin"],
                    "bundle": str(bundle),
                    "pep": str(bundle / f"{code}.pep"),
                    "cds": str(bundle / f"{code}.cds"),
                    "gff": str(bundle / f"{code}.new.gff"),
                    "lens": str(bundle / f"{code}.lens"),
                }
            )


def load_manifest(path: Path) -> list[dict[str, str]]:
    """读选择清单，返回与 discover_species 同构的物种列表。"""
    species: list[dict[str, str]] = []
    with path.open(encoding="utf-8") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            if not row.get("code") or not row.get("bundle"):
                continue
            species.append(
                {
                    "code": row["code"],
                    "order_dir": row.get("order_dir", ""),
                    "latin": row.get("latin", row["code"]),
                    "bundle": row["bundle"],
                }
            )
    return species


def main(argv: list[str] | None = None) -> int:
    """CLI：``scan --data-root <外层目录> [--orders …] [--codes …] [--out 清单.tsv]``。"""
    parser = argparse.ArgumentParser(description="扫描 WGDI 四件套数据目录，产出选择清单")
    parser.add_argument("--data-root", type=Path, required=True,
                        help="数据根 / 目目录 / 扁平物种目录均可")
    parser.add_argument("--codes", default="", help="只保留指定缩写，逗号分隔")
    parser.add_argument("--orders", default="", help="只保留指定目目录，逗号分隔")
    parser.add_argument("--limit", type=int, default=0, help="只保留前 N 个")
    parser.add_argument("--include-scaffolds", action="store_true",
                        help="连 scaffold/contig 级物种一起保留（仅在实验树内默认排除）")
    parser.add_argument("--exclude-list", type=Path, default=None,
                        help="显式指定排除清单 TSV（默认仅实验树内自动启用内置清单）")
    parser.add_argument("--out", type=Path, default=None,
                        help="选择清单 TSV 落盘路径；不给则只打印表格")
    parser.add_argument("--json", action="store_true", help="输出 JSON 格式")
    args = parser.parse_args(argv)

    resolved_root = args.data_root.resolve()
    species = discover_species(resolved_root)
    if args.include_scaffolds:
        scaffold_list: Path | None = None
    elif args.exclude_list is not None:
        scaffold_list = args.exclude_list.resolve()
    elif _is_inside_lab_tree(resolved_root):
        scaffold_list = DEFAULT_SCAFFOLD_EXCLUDED
    else:
        scaffold_list = None
    species = apply_filters(
        species,
        args.codes,
        args.orders,
        args.limit,
        args.include_scaffolds,
        scaffold_list=scaffold_list,
    )
    if not species:
        print("没有匹配到任何物种", file=sys.stderr)
        return 2
    if args.out:
        write_manifest(species, args.out)
    if args.json:
        print(
            json.dumps(
                {
                    "data_root": str(resolved_root),
                    "count": len(species),
                    "species": species,
                    "manifest": str(args.out) if args.out else "",
                },
                ensure_ascii=False,
                indent=2,
            )
        )
        return 0
    print(f"发现 {len(species)} 个物种（data_root={args.data_root}）")
    for item in species:
        print(f"{item['order_dir']}\t{item['code']}\t{item['latin']}\t{item['bundle']}")
    if args.out:
        print(f"选择清单：{args.out}")
    return 0