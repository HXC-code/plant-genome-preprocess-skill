# Scan：数据发现、清单选择与种间配对

`scan` 扫描任意四件套目录、按条件筛选、落盘选择清单 TSV；`wgdi-run --manifest`
消费清单。种内自比对默认跑清单里的全部物种；种间比较必须由人工显式指定物种对。

## 目录契约

```text
# 布局 A：目级分层
<数据根>/<中文目>_<拉丁目>/<缩写>/<缩写>.{pep,cds,new.gff,lens}
# 布局 B：扁平目录或单物种 bundle 目录
<数据根>/<缩写>/<缩写>.{pep,cds,new.gff,lens}
```

`--data-root` 可指数据根、单个目目录、扁平多物种目录或单个物种 bundle 目录。
四件套不齐的物种打印原因并跳过。内置 scaffold/contig 排除清单仅在实验树
（同级存在 `01_data` + `02_processed_data`）内默认启用；外部目录默认不过滤，
以免误伤外部物种缩写（可通过 `--exclude-list` 显式提供或 `--include-scaffolds` 关闭）。

## 命令

```powershell
# 扫目录，按缩写/目/数量筛选，落盘清单
python -m pgci_preprocess scan --data-root <数据目录> --codes Aai,Acf --limit 10 --out selection.tsv

# 种内自比对（默认运行清单中全部物种，无需 --lab-root 时传 --output-dir）
python -m pgci_preprocess wgdi-run --manifest selection.tsv --output-dir <输出目录> --stage all

# 种间比较（必须人工选定 --pair A:B 或 --pairs-file pairs.tsv，不自动全组合）
python -m pgci_preprocess wgdi-run --manifest selection.tsv --output-dir <输出目录> --pair Aai:Acf --dry-run
python -m pgci_preprocess wgdi-run --manifest selection.tsv --output-dir <输出目录> --pair Aai:Acf --stage all

# 不跑外部工具，只列将处理的物种或物种对
python -m pgci_preprocess wgdi-run --manifest selection.tsv --dry-run
```

## 清单契约（TSV，表头固定）

```text
code  order_dir  latin  bundle  pep  cds  gff  lens
```

每物种一行，四件套为绝对路径；`latin` 查缩写表，查不到退回缩写。
人为选择（哪些物种、哪个目、多少数量）在 scan 阶段完成并留痕，
运行阶段只消费清单，不再重新做选择。

## 种间对比规则（A vs B）

- **人工选对**：通过可重复的 `--pair CODE1:CODE2` 或两列 TSV `--pairs-file pairs.tsv` 显式指定要对比的物种对，不自动展开全部组合。
- **不跑串联清洗**：种间比较自动设置 `tandem = true`、不清洗 `blast`/`icl`，产物发布在 `<output-dir>/pairs/<A>_vs_<B>/`（9 个文件），用 `check-wgdi-outputs --inter-species` 校验。