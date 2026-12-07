"""点图里的物种显示名：拉丁名 + 属名缩写，例如 ``O. sativa``。

规则（用户 2026-12 定的）：

* 图上写**完整拉丁名**，属名缩成「首字母 + 句点」，种加词保留全拼：
  ``Oryza sativa`` → ``O. sativa``；
* 拉丁名用**斜体**（由 WGDI 的绘图代码以 ``style='italic'`` 实现，见
  ``vendor/wgdi/base.py``）；
* 同一物种自比时标签仍是这一个名字；跨物种对比时两个轴各自一个名字。

文件名（blast/icl/ks 等中间产物）继续沿用缩写，避免改动已有工作目录；
只有图上的标签用拉丁名。若确实要改文件名，用 :func:`slug` 生成
``O_sativa`` 这种文件系统安全的形式。
"""

from __future__ import annotations

import argparse
import re
import sys
from pathlib import Path

#: 资源表相对 pipeline 根目录的位置（``<pipeline>/code/resources``）。
RESOURCE_RELATIVE = Path("code") / "resources" / "species_abbreviations.tsv"


def abbreviate(latin: str) -> str:
    """``Oryza sativa`` -> ``O. sativa``；单名或空值原样返回。

    只缩写属名，种加词与后面的栽培品种/亚种部分保持不变。
    """
    text = " ".join((latin or "").split())
    if not text:
        return ""
    parts = text.split(" ")
    if len(parts) == 1:
        return parts[0]
    genus = parts[0]
    epithet = parts[1]
    # 属名可能带杂交符号（×）或括号；保留非字母前缀
    match = re.match(r"^([^A-Za-z]*)([A-Za-z].*)$", genus)
    prefix, core = (match.group(1), match.group(2)) if match else ("", genus)
    initial = core[:1].upper()
    rest = " ".join(parts[2:])
    abbreviated = f"{prefix}{initial}. {epithet}"
    return f"{abbreviated} {rest}".strip()


def slug(label: str) -> str:
    """把显示名转成文件名安全的形式：``O. sativa`` -> ``O_sativa``。"""
    text = (label or "").replace(".", "").strip()
    text = re.sub(r"[^0-9A-Za-z]+", "_", text)
    return re.sub(r"_+", "_", text).strip("_") or "NA"


def read_latin_names(resource_path: Path | str) -> dict[str, str]:
    """读 ``species_abbreviations.tsv``，返回 ``{abbreviation: latin_name}``。"""
    path = Path(resource_path)
    if not path.is_file():
        return {}
    mapping: dict[str, str] = {}
    with path.open(encoding="utf-8-sig", newline="") as handle:
        header = handle.readline().rstrip("\r\n").split("\t")
        try:
            code_index = header.index("abbreviation")
            latin_index = header.index("latin_name")
        except ValueError:
            return {}
        for line in handle:
            cells = line.rstrip("\r\n").split("\t")
            if len(cells) <= max(code_index, latin_index):
                continue
            code = cells[code_index].strip()
            latin = cells[latin_index].strip()
            if code and latin:
                mapping.setdefault(code, latin)
    return mapping


def _resource_paths(root: Path):
    """资源表可能的两个位置：仓库布局 ``<root>/code/resources`` 与
    分发布局的 ``<root>/resources``。"""

    yield root / RESOURCE_RELATIVE
    yield root / "resources" / "species_abbreviations.tsv"


def load_labels(pipeline_root: Path | str) -> dict[str, str]:
    """返回 ``{缩写: 图上显示名}``；向上搜索资源表，缺失时返回空表。"""

    start = Path(pipeline_root)
    for base in (start, *start.parents):
        for candidate in _resource_paths(base):
            names = read_latin_names(candidate)
            if names:
                return {code: abbreviate(latin) for code, latin in names.items()}
    return {}


def label_for(code: str, labels: dict[str, str]) -> str:
    """取显示名；查不到就退回缩写，绝不返回空字符串。"""
    return labels.get(code) or code


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(
        description="打印点图用的物种显示名（拉丁名，属名缩写）。"
    )
    parser.add_argument("codes", nargs="+", help="物种缩写，例如 Ako Cbj")
    parser.add_argument(
        "--pipeline-root",
        default=str(Path(__file__).resolve().parent),
        help="从这里向上搜索 species_abbreviations.tsv（仓库或分发布局都适用）",
    )
    parser.add_argument("--slug", action="store_true", help="输出文件名安全形式")
    args = parser.parse_args(argv)

    labels = load_labels(args.pipeline_root)
    for code in args.codes:
        label = label_for(code, labels)
        print(slug(label) if args.slug else label)
    return 0


if __name__ == "__main__":
    sys.exit(main())
