#!/usr/bin/env bash
# =============================================================================
#  step5_build_species_tree.sh —— 第 5 步：构建物种系统发育树（“宜粗不宜细”版）
#
#  流程：pep -> OrthoFinder 找单拷贝直系同源基因(SNCOG)
#        -> MAFFT 比对 (可选 trimAl 修剪)
#        -> 拼接超矩阵(step5_concat_alignments.py)
#        -> IQ-TREE(主树, UFBoot) + FastTree(30秒速览树, 先看大致拓扑)
#
#  典型用法：
#    bash step5_build_species_tree.sh \
#        --pep-dir 02_wgdi/pep --species-list species.list \
#        --outdir 05_tree --threads 16
#
#  只要速览（不做精确树）：
#    bash step5_build_species_tree.sh ... --quick
#
#  已经有 OrthoFinder 结果，跳过第一步：
#    bash step5_build_species_tree.sh --sncog-dir OrthoFinder/Results_X/Single_Copy_Orthologue_Sequences ...
# =============================================================================
set -euo pipefail
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"

PEP_DIR=""; SPECIES_LIST=""; OUTDIR="05_tree"; THREADS=8
MODE="full"; SNCCOG_DIR=""; BOOT=1000; MODEL="MFP"; ONLY_QUICK=0; NO_TRIM=0

usage() {
  cat <<'EOF'
用法: bash step5_build_species_tree.sh [选项]

必需（二选一）:
  --pep-dir DIR         各物种 pep 蛋白 FASTA 所在目录（每个物种一个 .fa/.fasta 文件）
  --sncog-dir DIR       已有 OrthoFinder 的 Single_Copy_Orthologue_Sequences 目录（跳过 orthofinder）
  --species-list FILE   物种代码清单（每行第一个字段是代码，须与蛋白ID前缀一致）

其他:
  --outdir DIR          输出目录（默认 05_tree）
  --threads N           线程数（默认 8）
  --boot N              IQ-TREE 超快自举次数（默认 1000；赶时间用 100）
  --model STR           IQ-TREE 模型（默认 MFP=ModelFinder 自动选；蛋白也可直接给 LG+G4）
  --quick               只用 FastTree 出速览树（最粗最快，适合先看拓扑）
  --no-trim             不做 trimAl 修剪（SNCOG 通常不需要修剪）
EOF
}

while [[ $# -gt 0 ]]; do
  case "$1" in
    --pep-dir) PEP_DIR="$2"; shift 2 ;;
    --species-list) SPECIES_LIST="$2"; shift 2 ;;
    --sncog-dir) SNCCOG_DIR="$2"; MODE="sncog"; shift 2 ;;
    --outdir) OUTDIR="$2"; shift 2 ;;
    --threads) THREADS="$2"; shift 2 ;;
    --boot) BOOT="$2"; shift 2 ;;
    --model) MODEL="$2"; shift 2 ;;
    --quick) ONLY_QUICK=1; shift ;;
    --no-trim) NO_TRIM=1; shift ;;
    -h|--help) usage; exit 0 ;;
    *) echo "未知参数: $1"; usage; exit 1 ;;
  esac
done

[[ -n "$SPECIES_LIST" ]] || { echo "[错误] 必须给 --species-list"; exit 1; }
[[ -f "$SPECIES_LIST" ]] || { echo "[错误] 找不到 $SPECIES_LIST"; exit 1; }
if [[ "$MODE" == "full" && -z "$PEP_DIR" ]]; then echo "[错误] 需要 --pep-dir 或 --sncog-dir"; exit 1; fi

mkdir -p "$OUTDIR"
LOG="$OUTDIR/step5.log"
: > "$LOG"
say(){ echo "[$(date +%H:%M:%S)] $*" | tee -a "$LOG"; }

# ---------------- 依赖检查 ----------------
need=()
if [[ "$MODE" == "full" ]]; then need+=(orthofinder); fi
need+=(mafft)
MISSING=()
for t in "${need[@]}"; do command -v "$t" >/dev/null 2>&1 || MISSING+=("$t"); done
if [[ $ONLY_QUICK -eq 0 ]] && ! command -v iqtree2 >/dev/null 2>&1 && ! command -v iqtree3 >/dev/null 2>&1 && ! command -v iqtree >/dev/null 2>&1; then
  MISSING+=("iqtree2(iqtree3亦可)")
fi
if [[ $ONLY_QUICK -eq 1 ]] && ! command -v FastTree >/dev/null 2>&1 && ! command -v fasttree >/dev/null 2>&1; then
  MISSING+=("FastTree")
fi
if [[ ${#MISSING[@]} -gt 0 ]]; then
  say "[缺少依赖] ${MISSING[*]}"
  cat <<'EOF' | tee -a "$LOG"
  安装方式（推荐用独立 conda 环境，不要污染系统 python）：
    mamba create -n wgdi -c conda-forge -c bioconda \
        orthofinder mafft trimal iqtree diamond wgdi
    mamba activate wgdi
  或（无 conda 时用静态包）：
    IQ-TREE : https://github.com/iqtree/iqtree2/releases  解压后把 bin 加入 PATH
    MAFFT   : conda / apt install mafft
    FastTree: 可选，--quick 模式用
EOF
  exit 1
fi

# ---------------- 1. OrthoFinder ----------------
if [[ "$MODE" == "full" ]]; then
  say "1/5 运行 OrthoFinder（结果粗但稳，输出自带物种树）"
  OF_DIR="$OUTDIR/orthofinder"
  mkdir -p "$OF_DIR/in"
  # 收集 pep
  n=0
  for f in "$PEP_DIR"/*.fa "$PEP_DIR"/*.fasta "$PEP_DIR"/*.fa.gz "$PEP_DIR"/*.fasta.gz; do
    [[ -e "$f" ]] || continue
    cp "$f" "$OF_DIR/in/"; n=$((n+1))
  done
  [[ $n -gt 0 ]] || { echo "[错误] $PEP_DIR 下没有 .fa/.fasta 蛋白文件"; exit 1; }
  say "  收集到 $n 个物种的 pep"
  ( cd "$OUTDIR" && orthofinder -f "$OF_DIR/in" -t "$THREADS" -S diamond -M mafft -T fasttree \
      -o "$OF_DIR/run" ) 2>&1 | tee -a "$LOG"
  RES=$(find "$OF_DIR" -maxdepth 3 -type d -name "Results_*" | sort | tail -1)
  [[ -n "$RES" ]] || { echo "[错误] 没找到 orthofinder Results_* 目录"; exit 1; }
  SNCCOG_DIR="$RES/Single_Copy_Orthologue_Sequences"
  say "  OrthoFinder 自带物种树: $RES/Species_Tree/SpeciesTree_rooted.txt （可先直接看）"
fi

# ---------------- 2. MAFFT 比对 ----------------
say "2/5 MAFFT 比对 SNCOG"
ALN_RAW="$OUTDIR/aln"
mkdir -p "$ALN_RAW"
JOBS="$THREADS"
if command -v parallel >/dev/null 2>&1; then
  find "$SNCCOG_DIR" -maxdepth 1 -type f \( -name "*.fa" -o -name "*.fasta" -o -name "*.faa" \) -print0 \
  | parallel -0 -j "$JOBS" 'b=$(basename {}); o="$0/'"$ALN_RAW"'/$b"; [[ -s "$o" ]] || mafft --auto --thread 1 --quiet {} > "$o"' "$ALN_RAW"
else
  find "$SNCCOG_DIR" -maxdepth 1 -type f \( -name "*.fa" -o -name "*.fasta" -o -name "*.faa" \) -print0 \
  | xargs -0 -I{} -P "$JOBS" bash -c 'b=$(basename "{}"); o="'"$ALN_RAW"'/$b"; [[ -s "$o" ]] || mafft --auto --thread 1 --quiet "{}" > "$o"'
fi
say "  比对完成: $(ls "$ALN_RAW" | wc -l) 个 OG 比对文件"

# ---------------- 3. 可选 trimAl ----------------
ALN_USE="$ALN_RAW"
if [[ "$NO_TRIM" == "0" ]] && command -v trimal >/dev/null 2>&1; then
  say "3/5 trimAl 修剪（-automated1）"
  ALN_TRIM="$OUTDIR/aln_trimmed"; mkdir -p "$ALN_TRIM"
  find "$ALN_RAW" -maxdepth 1 -type f -print0 \
  | xargs -0 -I{} -P "$JOBS" bash -c 'b=$(basename "{}"); trimal -in "{}" -out "'"$ALN_TRIM"'/$b" -automated1 -quiet'
  ALN_USE="$ALN_TRIM"
else
  say "3/5 跳过 trimAl（未安装或 --no-trim）"
fi

# ---------------- 4. 拼接超矩阵 ----------------
say "4/5 拼接超矩阵"
python3 "$SCRIPT_DIR/step5_concat_alignments.py" \
  --aln-dir "$ALN_USE" --species-list "$SPECIES_LIST" \
  --out-prefix "$OUTDIR/supermatrix" 2>&1 | tee -a "$LOG"

# ---------------- 5. 建树 ----------------
say "5/5 建树"
if [[ $ONLY_QUICK -eq 1 ]]; then
  if command -v FastTree >/dev/null 2>&1; then FT=FastTree; else FT=fasttree; fi
  "$FT" -lg "$OUTDIR/supermatrix.fa" > "$OUTDIR/tree_quick.nwk" 2>>"$LOG"
  say "  速览树(FastTree): $OUTDIR/tree_quick.nwk"
else
  IQ="iqtree2"; command -v iqtree2 >/dev/null 2>&1 || IQ="iqtree3"; command -v "$IQ" >/dev/null 2>&1 || IQ="iqtree"
  "$IQ" -s "$OUTDIR/supermatrix.fa" -p "$OUTDIR/supermatrix.partitions" \
        -m "$MODEL" -B "$BOOT" -T "$THREADS" --prefix "$OUTDIR/iqtree" -quiet 2>&1 | tee -a "$LOG"
  cp "$OUTDIR/iqtree.treefile" "$OUTDIR/tree_final.nwk"
  say "  主树(IQ-TREE): $OUTDIR/tree_final.nwk"
  if command -v FastTree >/dev/null 2>&1 || command -v fasttree >/dev/null 2>&1; then
    if command -v FastTree >/dev/null 2>&1; then FT=FastTree; else FT=fasttree; fi
    "$FT" -lg "$OUTDIR/supermatrix.fa" > "$OUTDIR/tree_quick.nwk" 2>>"$LOG"
    say "  速览树(FastTree): $OUTDIR/tree_quick.nwk （先用它看大拓扑）"
  fi
fi

say "完成。下一步（第6步）:"
cat <<EOF | tee -a "$LOG"
  python3 $SCRIPT_DIR/step6_tree_compare.py \
      --own $OUTDIR/tree_final.nwk --ref 文献树.nwk \
      --outdir $OUTDIR/compare --name-map name_map.tsv
  python3 $SCRIPT_DIR/step6_duplication_events.py \
      --tree $OUTDIR/tree_final.nwk --wgdi-dir 04_wgdi --outdir $OUTDIR/dup_nodes
EOF
