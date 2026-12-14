#!/usr/bin/env python3
"""薄转发壳：实现已收编进 ``pgci_preprocess.batch_driver``。

推荐直接用包 CLI：``python -m pgci_preprocess prepare-batch …``。
本文件保留旧入口路径，参数原样转发。
"""
import sys
from pathlib import Path

_BASE = Path(__file__).resolve().parents[1]
for _SRC in (_BASE / "src", _BASE / "pipeline" / "code" / "src"):
    if (_SRC / "pgci_preprocess").is_dir() and str(_SRC) not in sys.path:
        sys.path.insert(0, str(_SRC))

from pgci_preprocess.batch_driver import main  # noqa: E402

if __name__ == "__main__":
    sys.exit(main())