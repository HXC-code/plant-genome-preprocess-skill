#!/usr/bin/env python3
# 造一套最小合成数据用于自测（真实数据到位后这套可直接删掉）
import os, random
import numpy as np

BASE = os.path.dirname(os.path.abspath(__file__))
SP = ["Ath", "Aly", "Cru", "Bna", "Bst", "Esa", "Out"]
random.seed(7); np.random.seed(7)

os.makedirs(f"{BASE}/aln", exist_ok=True)
os.makedirs(f"{BASE}/wgdi", exist_ok=True)

with open(f"{BASE}/species.list", "w") as fh:
    for s in SP:
        fh.write(f"{s}\t{s}_test\n")

# ---- 上游 OD 比对文件（7个物种，长度50；OG3 故意缺 Esa 测试覆盖度告警）
ogs = [f"OG{i:07d}" for i in range(1, 6)]
for og in ogs:
    L = 50
    lines = []
    for s in SP:
        if og == "OG0000003" and s == "Esa":
            continue
        seq = "".join(random.choice("ACDEFGHIKLMNPQRSTVWY") for _ in range(L))
        lines.append(f">{s}_gene{og[-4:]}\n{seq}")
    open(f"{BASE}/aln/{og}.fa", "w").write("\n".join(lines) + "\n")

# ---- 自身树（含支持值、枝长、单引号标签测试）
own = ("((((Ath:0.05,Aly:0.06)95:0.02,Cru:0.08)88:0.03,"
       "(Bna:0.05,Bst:0.04)97:0.02)92:0.05,(Esa:0.10,'Out group':0.12)100:0.01);")
open(f"{BASE}/own.nwk", "w").write(own + "\n")
# ---- 文献树（故意制造分歧：Esa 放进了十字花科内部）
ref = ("((((Ath:0.06,Aly:0.05)90:0.02,(Cru:0.07,Esa:0.09)60:0.03)80:0.02,"
       "(Bna:0.04,Bst:0.05)95:0.01):0.05,'Out group':0.2);")
open(f"{BASE}/ref.nwk", "w").write(ref + "\n")

def ks_mix(n, peaks):
    parts = []
    for i, (mu, sd, w) in enumerate(peaks):
        parts.append(np.random.normal(mu, sd, int(n * w)))
    return np.abs(np.concatenate(parts))

PAIRS = {
    "Ath.Aly": [(0.22, 0.06, 0.5), (1.20, 0.18, 0.5)],
    "Cru.Bna": [(0.24, 0.07, 0.5), (1.15, 0.2, 0.5)],
    "Ath.Cru": [(0.25, 0.07, 0.5), (1.18, 0.2, 0.5)],
    "Aly.Cru": [(0.23, 0.06, 0.5), (1.22, 0.2, 0.5)],
    "Bna.Bst": [(0.26, 0.08, 0.6), (1.10, 0.25, 0.4)],
    "Ath.Bna": [(0.24, 0.07, 0.4), (1.19, 0.22, 0.6)],
    "Esa.Cru": [(0.28, 0.09, 0.5), (1.30, 0.25, 0.5)],
    "Ath.Ath": [(0.30, 0.08, 0.6), (0.90, 0.2, 0.4)],
    "Bna.Bna": [(0.28, 0.07, 0.5), (1.00, 0.25, 0.5)],
}
for pair, comps in PAIRS.items():
    a, b = pair.split(".")
    n = 600
    ks = ks_mix(n, comps)
    rows = [f"# {a} {b}"]
    for i in range(n):
        blk = i // 40 + 1
        rows.append(f"{blk}\t{a}_g{i:05d}\t{b}_g{i:05d}\t{ks[i]:.4f}\t{i%3}")
    open(f"{BASE}/wgdi/{a}.{b}.ks", "w").write("\n".join(rows) + "\n")
    coll = [f"# {a} & {b}", f"# {a} {b} 15"]
    k = 0
    for blk in range(1, 16):
        coll.append(f" {blk}: {a}_g{k:05d} {b}_g{k:05d} +")
        for j in range(40):
            if k + j < n:
                coll.append(f"  {a}_g{k+j:05d} {b}_g{k+j:05d} +")
        k += 40
    open(f"{BASE}/wgdi/{a}.{b}.collinearity", "w").write("\n".join(coll) + "\n")

print("test data ready")
