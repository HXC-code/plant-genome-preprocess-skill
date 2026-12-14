#!/usr/bin/env python3
"""在隔离 fixture 实验根上跑新 CLI 全链（DIAMOND → 点图 → 共线性 → Ks）并验收。

零 bash 依赖。用法::

    python tools/run_wgdi_smoke.py /path/to/smoke_lab [--python /path/to/python]

验收判据：每个物种在 ``04_wgdi/<目>/<缩写>/`` 下有合法 kp.png / pf.png 且
``.ks`` 有有效行。结果写 ``smoke_status.tsv`` 与 ``smoke_report.json``。
"""
from __future__ import annotations

import argparse
import hashlib
import json
import os
import shutil
import subprocess
import sys
from pathlib import Path

TOOLS_DIR = Path(__file__).resolve().parent
CODE_ROOT = TOOLS_DIR.parent
PIPELINE_ROOT = CODE_ROOT.parent
SRC = CODE_ROOT / "src"
sys.path.insert(0, str(SRC))

PNG_MAGIC = b"\x89PNG\r\n\x1a\n"


def valid_png(path: Path) -> bool:
    if not path.is_file() or path.stat().st_size < 10_000:
        return False
    with path.open("rb") as handle:
        return handle.read(8) == PNG_MAGIC


def ks_rows(path: Path) -> int:
    if not path.is_file():
        return 0
    rows = 0
    with path.open(encoding="utf-8", errors="replace") as handle:
        header = handle.readline().rstrip("\n").split("\t")
        if "ks_NG86" not in header:
            return 0
        index = header.index("ks_NG86")
        for line in handle:
            parts = line.rstrip("\n").split("\t")
            if len(parts) > index:
                try:
                    float(parts[index])
                    rows += 1
                except ValueError:
                    continue
    return rows


def tool_version(name: str) -> str:
    found = shutil.which(name)
    if not found:
        return "NOT_FOUND"
    flag = "--version" if name != "yn00" else "-v"
    try:
        done = subprocess.run([found, flag], capture_output=True, text=True, timeout=30)
        return (done.stdout or done.stderr).strip().splitlines()[0][:120]
    except (OSError, subprocess.SubprocessError, IndexError):
        return "UNKNOWN"


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def collect_report(root: Path) -> int:
    """验收已跑完的 fixture：逐物种查产物，写 status/report，返回退出码。"""
    manifest = json.loads((root / "fixture_manifest.json").read_text(encoding="utf-8"))
    results = []
    failures = 0
    for item in manifest["selection"]["species"]:
        code, order = item["code"], item["order_dir"]
        pub = root / "04_wgdi" / order / code
        checks = {
            "kp_png": valid_png(pub / f"{code}.kp.png"),
            "pf_png": valid_png(pub / f"{code}.pf.png"),
            "dotplot_png": valid_png(pub / f"{code}.png"),
            "ks_rows": ks_rows(pub / f"{code}.ks"),
        }
        ok = checks["kp_png"] and checks["pf_png"] and checks["ks_rows"] > 0
        failures += 0 if ok else 1
        results.append({"code": code, "order_dir": order, "ok": ok, **checks})
        print(f"[{'PASS' if ok else 'FAIL'}] {order}/{code} {checks}")

    status = "PASS" if failures == 0 else "FAIL"
    (root / "smoke_status.tsv").write_text(
        f"status\t{status}\nspecies\t{len(results)}\nfailures\t{failures}\n",
        encoding="utf-8", newline="\n",
    )
    report = {
        "status": status,
        "fixture": str(root),
        "tools": {name: tool_version(name) for name in ("diamond", "muscle", "yn00", "perl")},
        "results": results,
        "artifacts": {
            path.relative_to(root).as_posix(): sha256(path)
            for path in sorted((root / "04_wgdi").rglob("*"))
            if path.is_file() and path.suffix in {".ks", ".csv", ".tsv"}
        },
    }
    (root / "smoke_report.json").write_text(
        json.dumps(report, ensure_ascii=False, indent=2) + "\n", encoding="utf-8"
    )
    print(f"[{status}] smoke 完成；status=smoke_status.tsv report=smoke_report.json")
    return 0 if failures == 0 else 1


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("fixture", type=Path, help="build_wgdi_smoke_fixture.py 产出的实验根")
    parser.add_argument("--python", default=os.environ.get("WGDI_PYTHON", sys.executable),
                        help="能 import wgdi 的解释器（默认 WGDI_PYTHON 或当前解释器）")
    parser.add_argument("--workers", type=int, default=2)
    parser.add_argument("--threads", type=int, default=2)
    parser.add_argument("--shards", type=int, default=2)
    args = parser.parse_args(argv)
    root = args.fixture.resolve()
    if not (root / "fixture_manifest.json").is_file():
        print("错误：缺少 fixture_manifest.json", file=sys.stderr)
        return 2

    env = {
        **os.environ,
        "PYTHONPATH": str(SRC) + os.pathsep + os.environ.get("PYTHONPATH", ""),
        "PYTHONUTF8": "1",
        "PYTHONIOENCODING": "utf-8",
        "MPLBACKEND": "Agg",
        "WGDI_PYTHON": str(args.python),
    }
    cmd = [
        sys.executable, "-m", "pgci_preprocess", "wgdi-run",
        "--lab-root", str(root), "--stage", "all",
        "--workers", str(args.workers), "--threads", str(args.threads),
        "--shards", str(args.shards),
        # fixture 刻意选用 scaffold 清单内物种（如 Acc）做小样本，冒烟不受默认排除限制。
        "--include-scaffolds",
    ]
    log_path = root / "smoke_run.log"
    with log_path.open("w", encoding="utf-8") as log:
        done = subprocess.run(cmd, env=env, stdout=log, stderr=subprocess.STDOUT, check=False)
    if done.returncode != 0:
        print(f"[FAIL] wgdi-run exit={done.returncode}（日志 {log_path}）", file=sys.stderr)
        print(log_path.read_text(encoding="utf-8", errors="replace")[-4000:], file=sys.stderr)
        return done.returncode
    return collect_report(root)


if __name__ == "__main__":
    raise SystemExit(main())