#!/usr/bin/env python3
"""薄转发壳：实现已收编进 ``pgci_preprocess.wgdi_run``。

推荐直接用包 CLI：``python -m pgci_preprocess wgdi-run …``（或 dotplot / ks）。
本文件保留旧入口路径，参数原样转发。
"""
import sys
from pathlib import Path

_BASE = Path(__file__).resolve().parents[1]
for _SRC in (_BASE / "src", _BASE / "code" / "src"):
    if (_SRC / "pgci_preprocess").is_dir() and str(_SRC) not in sys.path:
        sys.path.insert(0, str(_SRC))

from pgci_preprocess.wgdi_run import main  # noqa: E402

if __name__ == "__main__":
    sys.exit(main())