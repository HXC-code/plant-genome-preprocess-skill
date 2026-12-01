#!/usr/bin/env bash
# 为单个物种跑出完整种内 WGDI 结果(8 阶段), 供 stage7 纳入.
# 用法:
#   bash run_one_species_self.sh Pst             # 全流程
#   bash run_one_species_self.sh 4309 --prepare  # 只准备(建库+复制+配置), 不跑 DIAMOND/WGDI
set -euo pipefail

token="${1:?需要 show_id、s<show_id> 或物种缩写, 如 Pst}"
mode="${2:-full}"
root="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd -P)"
cd "$root"

DIAMOND="${DIAMOND:-D:/ProgramFiles/bioinfo/bin/diamond.exe}"
mapping="code/resources/species_abbreviations.tsv"
[[ -s "$mapping" ]] || { echo "错误: 缺少物种缩写表 $mapping"; exit 1; }

if [[ "$token" =~ ^s?([0-9]+)$ ]]; then
  show_id="${BASH_REMATCH[1]}"
  label_id="$(awk -F'\t' -v id="$show_id" 'NR>1 && $1==id {print $5; exit}' "$mapping")"
else
  label_id="$token"
  show_id="$(awk -F'\t' -v code="$token" 'NR>1 && tolower($5)==tolower(code) {print $1; exit}' "$mapping")"
fi
[[ -n "$label_id" && -n "$show_id" ]] || { echo "错误: 缩写表中找不到 $token"; exit 1; }

legacy_id="s${show_id}"
source_id="$label_id"
if [[ ! -d "plant-genome-resources/analysis_v2/${source_id}" && -d "plant-genome-resources/analysis_v2/${legacy_id}" ]]; then
  source_id="$legacy_id"
fi
analysis_root="${PREPARED_DATA_ROOT:-$root/../02_processed_data}"
src="$analysis_root/${label_id}"
if [[ ! -d "$src" && -d "$analysis_root/${source_id}" ]]; then
  src="$analysis_root/${source_id}"
fi
if [[ ! -d "$src" && -d "plant-genome-resources/analysis_v2/${source_id}" ]]; then
  src="plant-genome-resources/analysis_v2/${source_id}"
fi
d="Auto_wgdi/${label_id}_base/${label_id}"

[[ -d "$src" ]] || { echo "错误: 找不到预处理目录 $src"; exit 1; }
for f in "${source_id}.pep" "${source_id}.cds" "${source_id}.new.gff" "${source_id}.lens"; do
  [[ -s "$src/$f" ]] || { echo "错误: 缺少 $src/$f"; exit 1; }
done

mkdir -p "$d/.wgdi_steps" Auto_pep/db
cp -f "$src/${source_id}.pep" "$d/${label_id}.pep"
cp -f "$src/${source_id}.cds" "$d/${label_id}.cds"
cp -f "$src/${source_id}.new.gff" "$d/${label_id}.new.gff"
cp -f "$src/${source_id}.lens" "$d/${label_id}.lens"

echo "[$label_id show_id=$show_id] 建 DIAMOND 库"
"$DIAMOND" makedb --in "$src/${source_id}.pep" --db "Auto_pep/db/${label_id}" --threads 8 --log > "Auto_pep/db/${label_id}.makedb.log" 2>&1

if [[ "$mode" == "prepare" ]]; then
  echo "[$label_id] prepare 模式: 已完成建库与输入复制, 跳过比对/WGDI"
  exit 0
fi

echo "[$label_id] DIAMOND 自比"
"$DIAMOND" blastp \
  --query "$src/${source_id}.pep" --db "Auto_pep/db/${label_id}" \
  --out "$d/${label_id}.blast" \
  --outfmt 6 qseqid sseqid pident length mismatch gapopen qstart qend sstart send evalue bitscore \
  --evalue 1e-5 --max-target-seqs 20 --threads 8 --block-size 4 \
  --comp-based-stats 0 --more-sensitive > "Auto_pep/${label_id}.blast.log" 2>&1
[[ -s "$d/${label_id}.blast" ]] || { echo "错误: DIAMOND 未产出 $d/${label_id}.blast"; exit 1; }

# 从已验证的种内模板派生配置，将旧模板代号替换为当前缩写
template="Auto_wgdi/Ggl_base/Ggl"
if [[ ! -d "$template" ]]; then
  template="Auto_wgdi/s2224_base/s2224"
fi
template_id="$(basename "$template" | cut -d_ -f1)"
sed "s/${template_id}/${label_id}/g" "$template/total.conf" > "$d/total.conf"
sed "s/${template_id}/${label_id}/g" "$template/run.sh" \
  | sed "s#wgdi -#bash \"$root/bin/wgdi\" -#g" > "$d/run.sh"
chmod +x "$d/run.sh"

echo "[$label_id] 跑 WGDI 8 阶段"
cd "$d"
bash run.sh > run.log 2>&1 || { echo "错误: WGDI 运行失败, 见 $d/run.log"; tail -20 run.log; exit 1; }

required=("${label_id}.png" "${label_id}.icl" "${label_id}.ks" "${label_id}.bi.csv" "${label_id}.bi.c.csv" "${label_id}.bk.png" "${label_id}.kp.png" "${label_id}.pf.png")
missing=()
for f in "${required[@]}"; do [[ -s "$f" ]] || missing+=("$f"); done
if (( ${#missing[@]} > 0 )); then
  echo "错误: 缺少产物: ${missing[*]}"; exit 1
fi
echo "[$label_id show_id=$show_id] ALL_DONE 8 文件齐全"
