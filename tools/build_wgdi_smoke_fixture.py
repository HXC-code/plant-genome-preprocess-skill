#!/usr/bin/env python3
"""从真实预处理产物构建隔离的 WGDI 冒烟实验根（lab-root 布局）。

每个物种取基因数最多的一条染色体、按起始位置取前 N 个基因，四件套同步子集化。
产物布局与 ``wgdi-run --lab-root`` 的契约一致::

    <output>/01_data/                     实验根标记（空目录即可）
    <output>/02_processed_data/<目>/<缩写>/<缩写>.{pep,cds,new.gff,lens}
    <output>/04_wgdi/  <output>/06_reports/

不复制任何运行时：冒烟直接用仓库的 ``code/src`` 与 ``bin/wgdi_entry.py``。

用法::

    python tools/build_wgdi_smoke_fixture.py \
        --data-root /path/to/02_processed_data/胡椒目_Piperales \
        --codes Ams,Acc --max-genes 800 --output-root /path/to/smoke_lab
"""
from __future__ import annotations

import argparse
import json
from collections import Counter
from pathlib import Path


def read_fasta(path: Path) -> dict[str, str]:
    records: dict[str, str] = {}
    current = ""
    chunks: list[str] = []
    for line in path.read_text(encoding="utf-8").splitlines():
        if not line:
            continue
        if line.startswith(">"):
            if current:
                records[current] = "".join(chunks)
            current = line[1:].split()[0]
            chunks = []
        else:
            chunks.append(line.strip())
    if current:
        records[current] = "".join(chunks)
    return records


def write_fasta(path: Path, ids: list[str], records: dict[str, str]) -> None:
    with path.open("w", encoding="utf-8", newline="\n") as handle:
        for gene_id in ids:
            handle.write(f">{gene_id}\n{records[gene_id]}\n")


def best_chromosome(rows: list[list[str]]) -> str:
    counts = Counter(row[0] for row in rows)
    return counts.most_common(1)[0][0]


def load_bundle(bundle: Path, chromosome: str | None, max_genes: int) -> dict[str, object]:
    code = bundle.name
    rows = [
        fields
        for line in (bundle / f"{code}.new.gff").read_text(encoding="utf-8").splitlines()
        if len(fields := line.split("\t")) == 7
    ]
    if not rows:
        raise ValueError(f"{code}: empty GFF")
    chromosome = chromosome or best_chromosome(rows)
    rows = [row for row in rows if row[0] == chromosome]
    rows.sort(key=lambda fields: int(fields[3]))
    rows = rows[:max_genes]
    if len(rows) < 5:
        raise ValueError(f"{code}: chromosome {chromosome} has fewer than five genes")

    chromosome_lengths: dict[str, int] = {}
    for line in (bundle / f"{code}.lens").read_text(encoding="utf-8").splitlines():
        sequence, length, _count = line.split("\t")
        chromosome_lengths[sequence] = int(length)
    if chromosome not in chromosome_lengths:
        raise ValueError(f"{code}: chromosome {chromosome} is absent from lens")

    gene_ids = [row[1] for row in rows]
    pep = read_fasta(bundle / f"{code}.pep")
    cds = read_fasta(bundle / f"{code}.cds")
    missing = [gene for gene in gene_ids if gene not in pep or gene not in cds]
    if missing:
        raise ValueError(f"{code}: missing sequences for {missing[:5]}")
    return {
        "code": code,
        "chromosome": chromosome,
        "chromosome_length": chromosome_lengths[chromosome],
        "rows": rows,
        "gene_ids": gene_ids,
        "pep": pep,
        "cds": cds,
    }


def write_bundle(output: Path, order_dir: str, bundle: dict[str, object]) -> None:
    code = str(bundle["code"])
    target = output / "02_processed_data" / order_dir / code
    target.mkdir(parents=True)
    rows = bundle["rows"]
    gene_ids = bundle["gene_ids"]
    assert isinstance(rows, list) and isinstance(gene_ids, list)
    (target / f"{code}.new.gff").write_text(
        "".join("\t".join(row) + "\n" for row in rows), encoding="utf-8", newline="\n"
    )
    (target / f"{code}.lens").write_text(
        f"{bundle['chromosome']}\t{bundle['chromosome_length']}\t{len(rows)}\n",
        encoding="utf-8",
        newline="\n",
    )
    write_fasta(target / f"{code}.pep", gene_ids, bundle["pep"])  # type: ignore[arg-type]
    write_fasta(target / f"{code}.cds", gene_ids, bundle["cds"])  # type: ignore[arg-type]


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data-root", type=Path, required=True,
                        help="目级目录（含若干物种子目录）或单个物种目录")
    parser.add_argument("--codes", default="", help="只取指定缩写，逗号分隔；默认全部")
    parser.add_argument("--chromosomes", default="",
                        help="按物种指定染色体，如 Ams=chr15,Acc=chr1；默认取基因最多的染色体")
    parser.add_argument("--max-genes", type=int, default=800)
    parser.add_argument("--output-root", type=Path, required=True)
    args = parser.parse_args(argv)
    if args.max_genes < 5:
        parser.error("--max-genes must be >= 5")

    data_root = args.data_root.resolve()
    output = args.output_root.resolve()
    if output.exists():
        raise FileExistsError(f"refusing to overwrite existing fixture: {output}")

    wanted = {item.strip() for item in args.codes.split(",") if item.strip()}
    chrom_map = dict(
        item.split("=", 1) for item in args.chromosomes.split(",") if "=" in item
    )
    # data_root 既可以是目目录（物种在其下），也可以是单个物种目录。
    if (data_root / f"{data_root.name}.pep").is_file():
        bundles = [(data_root.parent.name, data_root)]
    else:
        bundles = [
            (data_root.name, child)
            for child in sorted(data_root.iterdir())
            if child.is_dir() and (child / f"{child.name}.pep").is_file()
        ]
    if wanted:
        bundles = [(order, path) for order, path in bundles if path.name in wanted]
    if not bundles:
        raise ValueError(f"no species bundles found under {data_root}")

    output.mkdir(parents=True)
    (output / "01_data").mkdir()
    (output / "04_wgdi").mkdir()
    (output / "06_reports").mkdir()
    selection = []
    for order_dir, path in bundles:
        bundle = load_bundle(path, chrom_map.get(path.name), args.max_genes)
        write_bundle(output, order_dir, bundle)
        selection.append({
            "code": bundle["code"],
            "order_dir": order_dir,
            "chromosome": bundle["chromosome"],
            "genes": len(bundle["rows"]),  # type: ignore[arg-type]
        })
    manifest = {
        "status": "REAL_FIXTURE_READY_NOT_WGDI_RUN",
        "selection": {"method": "real preprocessing output subset", "species": selection},
    }
    (output / "fixture_manifest.json").write_text(
        json.dumps(manifest, ensure_ascii=False, indent=2) + "\n", encoding="utf-8"
    )
    print(json.dumps({"status": "READY", "root": str(output), "species": selection},
                     ensure_ascii=False, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())