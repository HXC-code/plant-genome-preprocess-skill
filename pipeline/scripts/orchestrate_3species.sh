#!/usr/bin/env bash
# 一次性串行完成 3 个新物种的种内 WGDI 结果, 并收尾更新 stage7.
# Dod (show_id=1629) 的 dotplot/icl/ks 已完成, 本脚本从剩余阶段接手.
# 注意: wgdi 的 Ks 输出行数本就远少于 icl 对数(并非所有共线性 pair 都能算出 Ks),
#       切勿用 "ks行数 >= icl行数+1" 判断完成 —— 那会永远等不到.
set -uo pipefail
root="/d/lab-task/03_code/pipeline"
cd "$root"

finish_marker="$root/scripts/.orchestrate_3species.done"
: > "$finish_marker.tmp" 2>/dev/null || true

d1629="$root/Auto_wgdi/Dod_base/Dod"
WGDI="$root/bin/wgdi"

log() { echo "[$(date '+%H:%M:%S')] $*"; }

# ---- 0. 校验 Dod Ks 有效性(非空 + 全6列 + 无 perl 报错) ----
n=$(wc -l < "$d1629/Dod.ks" 2>/dev/null || echo 0)
badcols=$(awk -F'\t' 'NF!=6{c++} END{print c+0}' "$d1629/Dod.ks" 2>/dev/null || echo 999)
perlerr=$(grep -c 'perl' "$d1629/step_ks.log" 2>/dev/null || echo 0)
log "Dod Ks: $n 行, 非常列 $badcols, perl报错 $perlerr"
if (( n < 1000 )) || (( badcols > 0 )) || (( perlerr > 0 )); then
  log "错误: Dod Ks 无效, 停止"; exit 1
fi

# ---- 1. Dod 剩余阶段 blockinfo/correspondence/blockks/kspeaks/peaksfit ----
cd "$d1629"
log "Dod 跑 blockinfo"
bash "$WGDI" -bi total.conf > step_bi.log 2>&1; echo "  bi EXIT=$? lines=$(wc -l < Dod.bi.csv 2>/dev/null)"
log "Dod 跑 correspondence"
bash "$WGDI" -c total.conf > step_bic.log 2>&1; echo "  bic EXIT=$? lines=$(wc -l < Dod.bi.c.csv 2>/dev/null)"
log "Dod 跑 blockks/kspeaks/peaksfit"
bash "$WGDI" -bk total.conf > step_bk.log 2>&1; echo "  bk EXIT=$?"
bash "$WGDI" -kp total.conf > step_kp.log 2>&1; echo "  kp EXIT=$?"
bash "$WGDI" -pf total.conf > step_pf.log 2>&1; echo "  pf EXIT=$?"
log "Dod 完成: $(ls Dod.png Dod.icl Dod.ks Dod.bi.csv Dod.bi.c.csv Dod.bk.png Dod.kp.png Dod.pf.png 2>/dev/null | wc -l)/8 文件"

# ---- 2. Pst 全流程(DIAMOND 自比 + WGDI 8 阶段, 含约47分钟的 Ks) ----
cd "$root"
log "开始 Pst 全流程"
bash scripts/run_one_species_self.sh Pst full || { log "错误: Pst 失败"; exit 1; }
log "Pst 完成"

# ---- 3. Bbl 全流程 ----
log "开始 Bbl 全流程"
bash scripts/run_one_species_self.sh Bbl full || { log "错误: Bbl 失败"; exit 1; }
log "Bbl 完成"

# ---- 4. 收尾: 更新 manifest + 重跑预检 ----
log "收尾: 更新 manifest 并重跑预检"
bash scripts/finalize_stage7.sh || { log "错误: 收尾失败"; exit 1; }

log "ALL_DONE Dod/Pst/Bbl 三个物种全部完成"
echo "ALL_DONE" > "$finish_marker"
