"""WGDI 启动入口。

本仓库的兼容补丁已直接写进 ``vendor/wgdi`` 源码：
  - base.py   ：config() 工具路径便携化、load_conf() 的 REMOVE_TANDEM 强制；
  - run.py    ：--remove-tandem / 末尾裸 -r、PAL2NAL 预检；
  - ks_peaks.py：tandem_length 的 int() 转换。
使用 vendor 时本文件只是薄启动器。

例外：对外发布包（build_release_package.py）按许可声明不携带 WGDI 源码，
运行环境是 pip 安装的原版 wgdi==0.75。检测到未打补丁的原版时，下面的
_release_fallback() 在运行时补上同一套行为；vendor 路径永远不会走到它。
"""
import os
import shutil
import sys
from pathlib import Path

_PROJECT_ROOT = Path(__file__).resolve().parent.parent


def _pal2nal_path():
    configured = os.environ.get("WGDI_PAL2NAL") or os.environ.get("PAL2NAL")
    if configured:
        path = Path(configured)
        return path.resolve() if path.is_file() else None
    candidates = (
        _PROJECT_ROOT / "external" / "pal2nal.v14" / "pal2nal.pl",
        _PROJECT_ROOT / "code" / "tools" / "pal2nal.v14" / "pal2nal.pl",
    )
    return next((path for path in candidates if path.is_file()), None)


def _release_fallback(base):
    """仅用于 pip 原版 wgdi==0.75（发布包场景）；vendor 已内置补丁，不会进入。"""
    try:  # matplotlib >= 3.9 移除了 cm.get_cmap
        import matplotlib
        import matplotlib.cm as cm
        if not hasattr(cm, "get_cmap") and hasattr(matplotlib, "colormaps"):
            cm.get_cmap = matplotlib.colormaps.get_cmap
    except Exception:
        pass

    original_config = base.config

    def config_with_portable_tools():
        items = dict(original_config())
        overrides = {
            f"{tool}_path": (
                os.environ.get(f"WGDI_{tool.upper()}")
                or os.environ.get(tool.upper())
                or shutil.which(tool)
            )
            for tool in ("mafft", "muscle", "yn00", "iqtree", "trimal", "fasttree", "divvier")
        }
        pal2nal = _pal2nal_path()
        if pal2nal:
            overrides["pal2nal_path"] = str(pal2nal)
        items.update({k: v for k, v in overrides.items() if v})
        return list(items.items())

    base.config = config_with_portable_tools

    original_str_to_bool = base.str_to_bool

    def str_to_bool(value):
        return value if isinstance(value, bool) else original_str_to_bool(value)

    base.str_to_bool = str_to_bool

    raw = sys.argv[1:]
    if "--remove-tandem" in raw or (raw and raw[-1] == "-r"):
        sys.argv = [a for a in sys.argv if a != "--remove-tandem"]
        if sys.argv[-1:] == ["-r"]:
            sys.argv.pop()
        original_load_conf = base.load_conf

        def load_conf_remove_tandem(file, section):
            options = original_load_conf(file, section)
            if section in {"correspondence", "blockks", "kspeaks"}:
                options = [(k, "false" if k == "tandem" else v) for k, v in options]
                if not any(k == "tandem" for k, _ in options):
                    options.append(("tandem", "false"))
            return options

        base.load_conf = load_conf_remove_tandem


import wgdi.base as _base

if not hasattr(_base, "REMOVE_TANDEM"):  # pip 原版 → 发布包兜底
    _release_fallback(_base)
    if "-ks" in sys.argv[1:] and _pal2nal_path() is None:
        print(
            "错误：PAL2NAL 未安装。请运行 "
            "`python code/tools/install_pal2nal.py`，或设置 WGDI_PAL2NAL。",
            file=sys.stderr,
        )
        raise SystemExit(2)

from wgdi.run import main  # noqa: E402  （必须在兜底补丁之后导入）

if __name__ == "__main__":
    sys.argv[0] = "wgdi"
    main()