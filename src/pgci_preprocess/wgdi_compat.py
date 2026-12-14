"""pip 原版 wgdi==0.75 的运行时兼容补丁——唯一补丁实现源。

历史上补丁有两种形态：``vendor/wgdi`` 源码级改写 + ``bin/wgdi_entry.py`` 的
运行时兜底，二者已漂移（兜底缺 ks/peaksfit/ks_peaks 的多处修复）。本模块把
全部补丁收敛为一份：方法体与经过生产验证的 vendor 补丁逐字一致，运行时绑定
到 pip 原版类上。等价性由冒烟数值对比验证（06_reports/work 存档）。

补丁清单（对应 vendor 与 pip 0.75 的 diff）：
  base.config         工具路径便携化（WGDI_X / X 环境变量 → PATH）
  base.load_conf      REMOVE_TANDEM 时强制 correspondence/blockks/kspeaks tandem=false
  base.read_ks        只读前 6 列 + 字符串索引（pandas 3.x / 数字 ID 兼容）
  base.gene_location  loc 列用 np.nan 初始化（pandas 3.x 字符串 dtype 赋值语义）
  base.pal2nal_path   pal2nal.pl 定位（环境变量 → 仓库内置 → 工作目录）
  block_ks.__init__   上游误读 remove_tandem 属性，应为 tandem
  ks.run 等五方法     断点续跑只保留已完成行、逐行 flush、工具失败诊断
  kspeaks.__init__    tandem_length 的 int() 转换（上游漏写）
  kspeaks.run         <2 块时 KDE 退化守卫（写占位图而非崩溃）
  peaksfit.kde_fit    curve_fit 失败回退 KDE 曲线
  peaksfit.run        <2 个值时守卫
  matplotlib>=3.9     cm.get_cmap shim

``--remove-tandem`` / 末尾裸 ``-r`` 的 argv 处理与 PAL2NAL 预检在
``bin/wgdi_entry.py``：wgdi.run 在 import 时即解析参数，必须先剥旗标再导入。

检测到 vendor 补丁版（base 已有 pal2nal_path）时 apply() 为空操作，
保证过渡期两条路线共用同一入口。
"""

from __future__ import annotations

import os
import shutil
import subprocess
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib
import matplotlib.pyplot as plt
from Bio import SeqIO
from Bio.Phylo.PAML import yn00
from scipy.optimize import curve_fit
from scipy.stats import gaussian_kde, linregress

import wgdi
import wgdi.base as base

_MODULE_DIR = Path(__file__).resolve().parent


# --------------------------------------------------------------------------- #
# base 补丁
# --------------------------------------------------------------------------- #


def _resolve_tool(environment_name, legacy_environment, command):
    configured = os.environ.get(environment_name) or os.environ.get(legacy_environment)
    return configured or shutil.which(command)


def pal2nal_path():
    """定位 pal2nal.pl：环境变量优先，其次仓库内置副本与工作目录。找不到返回 None。"""
    configured = os.environ.get("WGDI_PAL2NAL") or os.environ.get("PAL2NAL")
    if configured:
        path = Path(configured)
        return path.resolve() if path.is_file() else None
    candidates = []
    # 仓库布局：code/src/pgci_preprocess → code/tools；技能包镜像同理向上找。
    for parent in (_MODULE_DIR.parents[1], _MODULE_DIR.parents[2], Path.cwd()):
        candidates.append(parent / "tools" / "pal2nal.v14" / "pal2nal.pl")
        candidates.append(parent / "external" / "pal2nal.v14" / "pal2nal.pl")
    candidates.append(Path.cwd() / "code" / "tools" / "pal2nal.v14" / "pal2nal.pl")
    return next((path for path in candidates if path.is_file()), None)


def config():
    """Read configuration from the example conf.ini file, with portable tool paths."""
    import configparser

    conf = configparser.ConfigParser()
    conf.read(os.path.join(wgdi.__path__[0], "example/conf.ini"))
    items = dict(conf.items("ini"))
    overrides = {
        "mafft_path": _resolve_tool("WGDI_MAFFT", "MAFFT", "mafft"),
        "muscle_path": _resolve_tool("WGDI_MUSCLE", "MUSCLE", "muscle"),
        "yn00_path": _resolve_tool("WGDI_YN00", "YN00", "yn00"),
        "iqtree_path": _resolve_tool("WGDI_IQTREE", "IQTREE", "iqtree"),
        "trimal_path": _resolve_tool("WGDI_TRIMAL", "TRIMAL", "trimal"),
        "fasttree_path": _resolve_tool("WGDI_FASTTREE", "FASTTREE", "fasttree"),
        "divvier_path": _resolve_tool("WGDI_DIVVIER", "DIVVIER", "divvier"),
    }
    pal2nal = pal2nal_path()
    if pal2nal:
        overrides["pal2nal_path"] = str(pal2nal)
    for key, value in overrides.items():
        if value:
            items[key] = value
    return list(items.items())


def load_conf(file, section):
    """Load configuration items; REMOVE_TANDEM 时三节强制 tandem=false。"""
    import configparser

    conf = configparser.ConfigParser()
    conf.read(file)
    items = conf.items(section)
    if getattr(base, "REMOVE_TANDEM", False) and section in {
        "correspondence",
        "blockks",
        "kspeaks",
    }:
        items = [(k, "false" if k == "tandem" else v) for k, v in items]
        if not any(k == "tandem" for k, _ in items):
            items.append(("tandem", "false"))
    return items


def read_ks(file, col):
    """Read KS values from file and select specified column."""
    ks = pd.read_csv(file, sep="\t", usecols=[0, 1, 2, 3, 4, 5])
    ks.drop_duplicates(subset=["id1", "id2"], keep="first", inplace=True)
    ks[col] = ks[col].astype(float)
    ks = ks[ks[col] >= 0]
    ks.index = ks["id1"].astype(str) + "," + ks["id2"].astype(str)
    return ks[col]


def gene_location(gff, lens, step, position):
    """Calculate gene locations based on lens and step."""
    gff = gff[gff["chr"].isin(lens.index)].copy()
    if gff.empty:
        print("Stoped! \n\nChromosomes in gff file and lens file do not correspond.")
        exit(0)
    dict_chr = dict(zip(lens.index, np.append(np.array([0]), lens.cumsum()[:-1].values)))
    gff["loc"] = np.nan
    for name, group in gff.groupby("chr"):
        gff.loc[group.index, "loc"] = (dict_chr[name] + group[position]) * step
    return gff


# --------------------------------------------------------------------------- #
# block_ks 补丁（上游 __init__ 误读 remove_tandem 属性）
# --------------------------------------------------------------------------- #


def block_ks_init(self, options):
    # Default parameters
    self.markersize = 0.8
    self.figsize = "default"
    self.tandem_length = 200
    self.blockinfo_reverse = False
    self.tandem = False
    self.area = [0, 3]
    self.position = "order"
    self.ks_col = "ks_NG86"
    self.pvalue = 0.01

    # Overriding default parameters with options
    for k, v in options:
        setattr(self, str(k), v)
        print(f"{k} = {v}")

    # Parsing area as a float list
    self.area = [float(k) for k in str(self.area).split(",")]
    self.markersize = float(self.markersize)
    self.tandem_length = int(self.tandem_length)

    self.blockinfo_reverse = base.str_to_bool(self.blockinfo_reverse)
    self.tandem = base.str_to_bool(self.tandem)


# --------------------------------------------------------------------------- #
# ks 补丁（断点续跑只保留已完成行 / 逐行 flush / 工具失败诊断）
# --------------------------------------------------------------------------- #


def ks_run(self):
    # Load sequence data
    cds = SeqIO.to_dict(SeqIO.parse(self.cds_file, "fasta"))
    pep = SeqIO.to_dict(SeqIO.parse(self.pep_file, "fasta"))
    df_pairs = self.auto_file()

    # Keep only completed KS rows. Older WGDI versions wrote ID-only rows
    # after a failed alignment, which made later runs skip those pairs.
    ks_columns = ["id1", "id2", "ka_NG86", "ks_NG86", "ka_YN00", "ks_YN00"]
    completed = pd.DataFrame(columns=ks_columns)
    if os.path.exists(self.ks_file):
        existing = pd.read_csv(self.ks_file, sep="\t").drop_duplicates()
        required = ks_columns
        if all(column in existing.columns for column in required):
            for column in required[2:]:
                existing[column] = pd.to_numeric(existing[column], errors="coerce")
            completed = existing[
                existing["ks_NG86"].notna() | existing["ks_YN00"].notna()
            ][required].copy()
            if len(completed):
                completed["id"] = completed["id1"].astype(str) + "," + completed["id2"].astype(str)
                reverse = completed.copy()
                reverse["id"] = completed["id2"].astype(str) + "," + completed["id1"].astype(str)
                valid_ids = pd.concat([completed["id"], reverse["id"]])
                df_pairs.drop(np.intersect1d(df_pairs.index, valid_ids.to_numpy()), inplace=True)

    ks_file = open(self.ks_file, "w")
    ks_file.write("\t".join(["id1", "id2", "ka_NG86", "ks_NG86", "ka_YN00", "ks_YN00"]) + "\n")
    for row in completed[ks_columns].itertuples(index=False, name=None):
        ks_file.write("\t".join([str(i) for i in row]) + "\n")
    ks_file.flush()

    # Filter valid pairs based on sequence data
    df_pairs = df_pairs[
        (df_pairs[0].isin(cds.keys())) & (df_pairs[1].isin(cds.keys())) &
        (df_pairs[0].isin(pep.keys())) & (df_pairs[1].isin(pep.keys()))
    ]

    pairs = df_pairs[[0, 1]].to_numpy()

    if len(pairs) > 0 and pairs[0][0][:3] == pairs[0][1][:3]:
        allpairs = []
        pair_hash = {}
        for k in pairs:
            if k[0] + "," + k[1] in pair_hash or k[1] + "," + k[0] in pair_hash:
                continue
            else:
                pair_hash[k[0] + "," + k[1]] = 1
                pair_hash[k[1] + "," + k[0]] = 1
                allpairs.append(k)
        pairs = allpairs

    calculated = 0
    for k in pairs:
        cds_gene1, cds_gene2 = cds[k[0]], cds[k[1]]
        cds_gene1.id, cds_gene2.id = "gene1", "gene2"
        pep_gene1, pep_gene2 = pep[k[0]], pep[k[1]]
        pep_gene1.id, pep_gene2.id = "gene1", "gene2"

        # Write sequences to files
        SeqIO.write([cds[k[0]], cds[k[1]]], self.pair_cds_file, "fasta")
        SeqIO.write([pep[k[0]], pep[k[1]]], self.pair_pep_file, "fasta")

        # Compute Ka/Ks values
        kaks = self.pair_kaks(["gene1", "gene2"])
        if not kaks:
            print(f"Warning: KS calculation skipped {k[0]} {k[1]}")
            continue

        ks_file.write("\t".join([str(i) for i in list(k) + list(kaks)]) + "\n")
        ks_file.flush()
        calculated += 1

    ks_file.close()

    if len(pairs) > 0 and calculated == 0 and len(completed) == 0:
        raise RuntimeError(
            f"No valid KS values were calculated. Check Muscle, PAL2NAL and YN00 paths. "
            f"Configured paths: muscle={self.muscle_path}, "
            f"pal2nal={self.pal2nal_path}, yn00={self.yn00_path}"
        )

    # Clean up temporary files
    for file in [
        self.pair_pep_file, self.pair_cds_file, self.mrtrans, self.pair_yn,
        self.prot_align_file, "2YN.dN", "2YN.dS", "2YN.t", "rst", "rst1", "yn00.ctl", "rub"
    ]:
        try:
            os.remove(file)
        except OSError:
            pass


def ks_pair_kaks(self, k):
    if not self.align():
        return None
    pal = self.pal2nal()
    if not pal:
        return None

    kaks = self.run_yn00()
    if kaks is None:
        return None

    kaks_new = [
        kaks[k[0]][k[1]]["NG86"]["dN"], kaks[k[0]][k[1]]["NG86"]["dS"],
        kaks[k[0]][k[1]]["YN00"]["dN"], kaks[k[0]][k[1]]["YN00"]["dS"]
    ]
    return kaks_new


def ks_align(self):
    if self.align_software == "mafft":
        try:
            with open(self.prot_align_file, "wb") as output:
                subprocess.run(
                    [self.mafft_path, "--quiet", self.pair_pep_file],
                    stdout=output,
                    check=True,
                )
        except (subprocess.CalledProcessError, OSError) as e:
            print(f"Error while running MAFFT: {e}")
            return False

    elif self.align_software == "muscle":
        try:
            subprocess.run(
                [
                    self.muscle_path,
                    "-align",
                    self.pair_pep_file,
                    "-output",
                    self.prot_align_file,
                    "-quiet",
                ],
                check=True,
            )
        except (subprocess.CalledProcessError, OSError) as e:
            print(f"Error while running Muscle: {e}")
            return False

    return os.path.exists(self.prot_align_file) and os.path.getsize(self.prot_align_file) > 0


def ks_pal2nal(self):
    perl_executable = shutil.which("perl") or "perl"
    command = [
        perl_executable,
        self.pal2nal_path,
        self.prot_align_file,
        self.pair_cds_file,
        "-output",
        "paml",
        "-nogap"
    ]
    try:
        with open(self.mrtrans, "w") as output:
            subprocess.run(command, stdout=output, stderr=subprocess.PIPE, check=True)
    except Exception as e:
        print(f"Error while running PAL2NAL: {e}")
        return False
    return os.path.exists(self.mrtrans) and os.path.getsize(self.mrtrans) > 0


def ks_run_yn00(self):
    yn = yn00.Yn00()
    yn.alignment = self.mrtrans
    yn.out_file = self.pair_yn
    yn.set_options(icode=0, commonf3x4=0, weighting=0, verbose=1)

    try:
        run_result = yn.run(command=self.yn00_path)
    except Exception as e:
        print(f"Error while running YN00: {e}")
        run_result = None
    return run_result


# --------------------------------------------------------------------------- #
# kspeaks 补丁（tandem_length int 转换 + KDE 退化守卫）
# --------------------------------------------------------------------------- #


def kspeaks_init(self, options):
    # Default values
    self.tandem_length = 200
    self.figsize = 10, 6.18
    self.fontsize = 9
    self.block_length = 3
    self.area = 0, 3
    self.tandem = True

    # Set options passed in
    for k, v in options:
        setattr(self, str(k), v)
        print(f"{str(k)} = {v}")

    # Convert string values to lists of floats
    self.homo = [float(k) for k in self.homo.split(",")]
    self.ks_area = [float(k) for k in self.ks_area.split(",")]
    self.figsize = [float(k) for k in self.figsize.split(",")]
    self.area = [float(k) for k in self.area.split(",")]
    self.pvalue = float(self.pvalue)
    self.block_length = int(self.block_length)
    # 上游漏了这一行：conf 里写 tandem_length 时它是字符串，
    # remove_tandem 里与 float 比较会抛 TypeError。
    self.tandem_length = int(self.tandem_length)
    self.tandem = base.str_to_bool(self.tandem)


def kspeaks_run(self):
    """Main method to process the data, perform KDE, and generate the plot."""
    plt.rcParams["ytick.major.pad"] = 0
    fig, ax = plt.subplots(figsize=self.figsize)

    # Read the block info file
    bkinfo = pd.read_csv(self.blockinfo)
    bkinfo["chr1"] = bkinfo["chr1"].astype(str)
    bkinfo["chr2"] = bkinfo["chr2"].astype(str)
    bkinfo["length"] = bkinfo["length"].astype(int)

    # Filter based on block length and p-value
    bkinfo = bkinfo[(bkinfo["length"] > self.block_length) &
                    (bkinfo["pvalue"] < self.pvalue)]

    # Remove tandem duplications if needed
    if not self.tandem:
        bkinfo = self.remove_tandem(bkinfo)

    # Further filtering based on homozygous range and Ks area
    bkinfo = bkinfo[bkinfo[f"homo{self.multiple}"] >= self.homo[0]]
    bkinfo = bkinfo[bkinfo[f"homo{self.multiple}"] <= self.homo[1]]
    bkinfo = bkinfo[bkinfo["ks_median"] >= self.ks_area[0]]
    bkinfo = bkinfo[bkinfo["ks_median"] <= self.ks_area[1]]

    if len(bkinfo) < 2:
        bkinfo.to_csv(self.savefile, index=False)
        message = f"Insufficient valid KS data: {len(bkinfo)} block(s)"
        with open("kspeaks.no_data.txt", "w") as warning:
            warning.write(message + "\n")
        ax.text(0.5, 0.5, message, transform=ax.transAxes,
                ha="center", va="center", fontsize=18)
        ax.set_xlim(self.area)
        ax.set_axis_off()
        plt.subplots_adjust(left=0.09, right=0.96, top=0.93, bottom=0.12)
        plt.savefig(self.savefig, dpi=500)
        plt.show()
        return

    # Perform KDE on the Ks data
    kdemedian, kdeaverage, kdetotal = self.ks_kde(bkinfo)

    # Define the range for the x-axis (Ks values)
    dist_space = np.linspace(self.area[0], self.area[1], 500)

    # Plot the KDE results
    ax.plot(dist_space, kdemedian(dist_space), color="red", label="block median")
    ax.plot(dist_space, kdeaverage(dist_space), color="black", label="block average")
    ax.plot(dist_space, kdetotal(dist_space), color="blue", label="all pairs")

    # Set plot labels, grid, and limits
    ax.grid()
    ax.set_xlabel(r"${K_{s}}$", fontsize=20)
    ax.set_ylabel("Frequency", fontsize=20)
    ax.tick_params(labelsize=18)
    ax.set_xlim(self.area)
    ax.legend(fontsize=20)

    # Adjust layout for better display
    plt.subplots_adjust(left=0.09, right=0.96, top=0.93, bottom=0.12)

    # Save the figure
    plt.savefig(self.savefig, dpi=500)
    plt.show()

    # Save the filtered data to CSV
    bkinfo.to_csv(self.savefile, index=False)


# --------------------------------------------------------------------------- #
# peaksfit 补丁（curve_fit 失败回退 + 数据不足守卫）
# --------------------------------------------------------------------------- #


def peaksfit_kde_fit(self, data, x):
    kde = gaussian_kde(data)
    kde.set_bandwidth(bw_method=kde.factor / 3.)
    p = kde(x)
    guess = [1, 1, 1] * self.peaks
    try:
        popt, pcov = curve_fit(self.gaussian_fuc, x, p, guess, maxfev=80000)
    except (RuntimeError, ValueError) as error:
        message = f"Gaussian fit failed; using KDE curve instead: {error}"
        print(message)
        with open("peaksfit.fit_warning.txt", "w") as warning:
            warning.write(message + "\n")
        return p, []
    popt = [abs(k) for k in popt]
    data = []
    y = self.gaussian_fuc(x, *popt)
    for i in range(0, len(popt), 3):
        array = [popt[i], popt[i + 1], popt[i + 2]]
        data.append(self.gaussian_fuc(x, *array))
    slope, intercept, r_value, p_value, std_err = linregress(p, y)
    print("\nR-square: " + str(r_value ** 2))
    print("The gaussian fitting curve parameters are :")
    print("  |  ".join([str(k) for k in popt]))
    return y, data


def peaksfit_run(self):
    plt.rcParams["ytick.major.pad"] = 0
    fig, ax = plt.subplots(figsize=self.figsize)
    bkinfo = pd.read_csv(self.blockinfo)
    ks_median, ks_average, ks_total = self.ks_values(bkinfo)
    data = eval("ks_" + self.mode)
    data = [k for k in data if self.area[0] <= k <= self.area[1]]
    x = np.linspace(self.area[0], self.area[1], self.bins_number)

    if len(data) < 2:
        message = f"Insufficient valid KS data: {len(data)} value(s)"
        with open("peaksfit.no_data.txt", "w") as warning:
            warning.write(message + "\n")
        ax.text(0.5, 0.5, message, transform=ax.transAxes,
                ha="center", va="center", fontsize=18)
        ax.set_xlim(self.area)
        ax.set_axis_off()
        plt.subplots_adjust(left=0.09, right=0.96, top=0.93, bottom=0.12)
        plt.savefig(self.savefig, dpi=500)
        plt.show()
        return

    n, bins, patches = ax.hist(data, int(
        self.bins_number), density=1, facecolor="blue", alpha=0.3, label="Histogram")
    if self.histogram_only:
        pass
    else:
        y, fit = self.kde_fit(data, x)
        fit_label = "Gaussian fitting" if len(fit) else "KDE curve (fit failed)"
        ax.plot(x, y, color="black", linestyle="-", label=fit_label)
    ax.grid()
    ax.set_xlabel(r"${K_{s}}$", fontsize=20)
    ax.set_ylabel("Frequency", fontsize=20)
    ax.tick_params(labelsize=18)
    ax.legend(fontsize=20)
    ax.set_xlim(self.area)
    plt.subplots_adjust(left=0.09, right=0.96, top=0.93, bottom=0.12)
    plt.savefig(self.savefig, dpi=500)
    plt.show()
    sys.exit(0)


# --------------------------------------------------------------------------- #
# 绑定
# --------------------------------------------------------------------------- #


def apply() -> bool:
    """把补丁绑定到 pip 原版 wgdi。vendor 补丁版已内置补丁，返回 False 空操作。"""
    if hasattr(base, "pal2nal_path"):  # vendor 源码级补丁版
        return False
    if getattr(base, "_PGCI_COMPAT_APPLIED", False):
        return True

    # matplotlib >= 3.9 移除了 cm.get_cmap
    import matplotlib.cm as cm
    if not hasattr(cm, "get_cmap") and hasattr(matplotlib, "colormaps"):
        setattr(cm, "get_cmap", matplotlib.colormaps.get_cmap)

    base.REMOVE_TANDEM = False
    base.pal2nal_path = pal2nal_path
    base.config = config
    base.load_conf = load_conf
    base.read_ks = read_ks
    base.gene_location = gene_location

    from wgdi.block_ks import block_ks
    from wgdi.ks import ks
    from wgdi.ks_peaks import kspeaks
    from wgdi.peaksfit import peaksfit

    block_ks.__init__ = block_ks_init
    ks.run = ks_run
    ks.pair_kaks = ks_pair_kaks
    ks.align = ks_align
    ks.pal2nal = ks_pal2nal
    ks.run_yn00 = ks_run_yn00
    kspeaks.__init__ = kspeaks_init
    kspeaks.run = kspeaks_run
    peaksfit.kde_fit = peaksfit_kde_fit
    peaksfit.run = peaksfit_run

    base._PGCI_COMPAT_APPLIED = True
    return True