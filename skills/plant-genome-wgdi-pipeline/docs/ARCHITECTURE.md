# Architecture

## Layers

| 层 | 目录 | 责任 |
| --- | --- | --- |
| 库实现 | `src/pgci_preprocess/` | 解析、转换、选择、QC、验证和 CLI |
| 稳定入口 | `scripts/` | 预处理、自比对、同源比对和总控 |
| 可选运行器 | `scripts/optional/` | BLAST 与 WGDI 的辅助入口 |
| 工具 | `tools/` | 配置生成、串联过滤、安装和迁移辅助 |
| 兼容层 | `compat/` | 旧编号脚本、同源总控与旧 CLI 包装 |
| 静态资源 | `resources/` | 物种缩写、格式例外和 scaffold 排除表 |
| 本机依赖 | `vendor/` | 不进入 Git 的 WGDI 本地副本 |

## Data flow

```text
01_data
  → scripts/preprocess_complete_species.py
  → 02_processed_data/<order>/<code>/
  → scripts/run_wgd_parallel.py
  → 04_wgdi/<order>/<code>/

02_processed_data
  → compat/run_homology.sh
  → DIAMOND/BLAST
  → WGDI dotplot/collinearity
```

代码区不接收序列、图片、QC、索引或缓存。

## Path discovery

- 实验根由 `01_data` + `02_processed_data` 识别。
- Python 包根由 `src/pgci_preprocess` 识别。
- 不按 `parents[N]` 假定固定层级。
- `run_wgd_parallel.py` 只从自身位置推导仓库根。

## Invariants

- `src/pgci_preprocess` 是唯一实现源。
- `scripts/` 不复制业务逻辑，只负责参数和调度。
- 四件套成组生成、成组验证、成组使用。
- 旧命令只通过 `compat/` 转发，不参与新功能开发。
- 新增功能必须有测试；一次性脚本放 `06_reports/work/`，不进入代码仓。
