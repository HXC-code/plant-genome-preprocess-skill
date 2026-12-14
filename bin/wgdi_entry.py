"""WGDI 启动入口（唯一入口，vendor 与 pip 两条路线共用）。

pip 原版 wgdi==0.75 的全部兼容补丁收敛在 ``pgci_preprocess.wgdi_compat``，
本文件只做三件事：
  1. 识别路线：vendor 补丁版（base 已有 pal2nal_path）原样放行，
     其 run.py 自带 --remove-tandem / 末尾裸 -r / PAL2NAL 预检；
  2. pip 路线：先剥 --remove-tandem / 末尾裸 -r（wgdi.run 在 import 时解析
     参数），应用 compat 补丁并设置 base.REMOVE_TANDEM，再做 PAL2NAL 预检；
  3. 调用 wgdi.run.main。
"""
import sys
from pathlib import Path

_ENTRY_DIR = Path(__file__).resolve().parent
for _src in (
    _ENTRY_DIR.parent / "src",             # 扁平仓库 / GitHub 技能布局
    _ENTRY_DIR.parent / "code" / "src",    # 仓库 / fixture 布局
    _ENTRY_DIR.parent / "scripts",         # 技能包镜像布局
):
    if (_src / "pgci_preprocess").is_dir() and str(_src) not in sys.path:
        sys.path.insert(0, str(_src))

import wgdi.base as _base  # noqa: E402

_vendor = hasattr(_base, "pal2nal_path")

if not _vendor:
    from pgci_preprocess import wgdi_compat

    _raw = sys.argv[1:]
    _remove_tandem = "--remove-tandem" in _raw or (_raw and _raw[-1] == "-r")
    sys.argv = [a for a in sys.argv if a != "--remove-tandem"]
    if sys.argv[-1:] == ["-r"]:
        sys.argv.pop()

    wgdi_compat.apply()
    _base.REMOVE_TANDEM = bool(_remove_tandem)

    if "-ks" in sys.argv[1:] and wgdi_compat.pal2nal_path() is None:
        print(
            "错误：PAL2NAL 未安装。请运行 "
            "`python code/tools/install_pal2nal.py`，或设置 WGDI_PAL2NAL。",
            file=sys.stderr,
        )
        raise SystemExit(2)

from wgdi.run import main  # noqa: E402  （必须在剥旗标与补丁之后导入）

if __name__ == "__main__":
    sys.argv[0] = "wgdi"
    main()