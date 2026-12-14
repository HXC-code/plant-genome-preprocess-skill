# 串联重复三层清洗

默认三层全开，全部走 `wgdi-run` 显式旗标，不读环境变量。区块层在 `*.icl` 与
`*.bi.tf.csv` 各落一次——同一判据、两个落点，前一个决定 Ks 算不算这些块。

## 三层判据

| 层 | 作用对象 | 判据 | 旗标 |
| --- | --- | --- | --- |
| 源头层 | blast 基因对 | 同染色体、基因序差 ≤ `max_intervening+1` 的不同基因同源对整行剔除（MCScanX 相邻同源定义，Wang et al. 2012）；自比对对角线保留 | `--no-source-clean` 关闭；`--max-intervening` 默认 0=严格相邻 |
| 区块层（提前落点） | `{code}.icl` | 同染色体且 `\|start1-start2\| ≤ tandem_length` 或 `\|end1-end2\| ≤ tandem_length`（默认 200，单位基因序不是 bp）整块剔除（Sun et al. 2022, WGDI, Mol Plant）。坐标取块**首末行的 order**，照抄 WGDI `block_info.block_position` 的 `array[0]`/`array[-1]` | `--keep-tandem` 关闭；`--tandem-length`；`--min-block` 短块下限 |
| 区块层（复核落点） | `{code}.bi.tf.csv` | 同上，复用同一个 `is_tandem_block`。上游已删干净，正常情况剔除 0 块 | 同上 |
| WGDI 内部 | correspondence/blockks/kspeaks | 配置 `tandem = false` + 运行时 `--remove-tandem` | 随 `--keep-tandem` 联动 |

**布尔语义：`tandem=false` 是删除，`true` 是保留**（官方文档与源码 0.4.9–0.8.0
逐版核对；"true 才是删除"系误读）。

## 数据流

- 源头清洗开启时 `-d`/`-icl`/`-bi` 吃 `{code}.blast.tf`，且不复用旧 icl。
- **区块层提前落点**：`-icl` 产出 `{code}.icl` 后立刻过滤成 `{code}.icl.tf`，
  `-ks` 与 `-bi` 都吃它。所以 `{code}.ks` 只含保留块的对，下游不必再回筛。
- 区块层复核：`-bi` 产出 `{code}.bi.csv` 后再过滤成 `{code}.bi.tf.csv`；
  `blockks`/`kspeaks`/`peaksfit` 一律吃它。
- 4.1.0 起 `{code}.bi.csv` 本身已是过滤后口径（与 `bi.tf.csv` 内容等价、仅行尾
  不同），不再是"全量块中间产物"。被删块清单查 `filter_icl.log`。
- 只适用于自比对；种间比较的串联判据无意义。

## 共线性留哪两份

交付目录里放两份，中间态不外发：

| 文件 | 吃什么输入 | 源头层 | 区块层 | 用途 |
|---|---|---|---|---|
| `{code}.icl.raw` | `{code}.blast` | 保留 | 保留 | 原始证据，看清洗前有多少串联重复 |
| `{code}.icl.tf` | `{code}.blast.tf` | 已剔 | 已剔 | **Ks 只吃这份** |
| `{code}.icl`（仅工作目录） | `{code}.blast.tf` | 已剔 | 未剔 | 中间态，区块判据要用它的首末 order |

`icl.raw` 走独立配置 `wgdi_raw_icl.conf`，不碰 `wgdi.conf`——后者是 Ks 链路的
配置，同物种并发会串。但它仍需 `prepare()` 暂存输入，所以 `--stage icl-raw`
要与 `--stage ks` 串行跑，别同时开。

Ces 实测三层单调递减：15 块 84 对（raw）→ 9 块 55 对（中间）→ 2 块 10 对（tf）。
`icl.raw` 与 4.0.x 时代发布的历史 `Ces.icl` **SHA-256 逐字节相同**，可作口径回归锚点。

## 为什么 peaksfit 不能加 tandem 参数

`wgdi/peaksfit.py` 里没有 tandem 任何代码：`__init__` 的通用 `setattr` 会把
配置里的 `tandem=false` 收下，但 `run()` 只读表取 `ks`/`ks_average`/`ks_median`
三列，从不查 `self.tandem`。写进去不报错、不生效。`block_ks.py`、`ks_peaks.py`、
`block_correspondence.py` 都有 `remove_tandem()`，唯独 `peaksfit` 没写。
唯一有效做法是喂已过滤的 `bi.tf.csv`——数据源里没有那些块，画出来就不会有。

## 实测口径（Ako 与 Ces）

- 区块层（Ako）：`tandem=true` 665 块 → `false` 192 块（删 71%）。
- 源头层严格相邻（Ako）：剔 2,865 同源对；放宽到 10 剔 11,198 对——**不要放宽**，
  宽口径误伤真实短共线性/近期片段重复（块 1067→729）。
- 提前落点（Ces，4.1.0 对拍）：共线性 9 块 → 2 块（删 7），Ks 计算对 55 → 10
  （YN00 少算 82%），`*.ks` 76 行 → 10 行；而 `bi.tf.csv`、`kp.png`、`pf.png`、
  `bk.png`、`bi.c.csv` 与改动前**逐字节相同**。Ks 中位数：全表 0.337 → 保留块
  0.7818，差 2.3 倍——这就是旧口径 `.ks` 不能直接做分布的原因。
- `tandem_length` 200→500 只多删 38 块，基本无效；`--min-block ≥10` 删 78% 块，
  最有效，但 6 个微块物种（Afm/Aon/Ces/Lmn/Wau/Zma）会被清零——它们的 pf 峰
  本就不能当 WGD 证据。

## 过滤后仍"看得到串联重复"的三类残留

1. Ks≈0 点堆（组装塌缩/haplotig，常跨 scaffold，几何判据管不到）；
2. 5–9 基因短线块（局部/片段重复，`block_length=5` 正好放行）；
3. 点图本身（已吃 blast.tf；`bi.csv` 在 4.1.0 起也不再有未过滤入口）。

## 单独补跑

```powershell
python -m pgci_preprocess filter-tandem-pairs <Code>.blast <Code>.new.gff <Code>.blast.tf
python -m pgci_preprocess filter-icl          <Code>.icl   <Code>.icl.tf
python -m pgci_preprocess filter-tandem       <Code>.bi.csv <Code>.bi.tf.csv
```

算法在包内 `pgci_preprocess.tandem`，runner 直接 import，不起子进程。
`filter-icl` 改完必须重跑该物种的 `-ks`（`--force`），否则旧的 `.ks` 还是全量口径。
