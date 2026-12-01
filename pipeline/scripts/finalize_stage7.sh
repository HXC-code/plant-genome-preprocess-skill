#!/usr/bin/env bash
# 把预检生成的 multisynteny_manifest_template.tsv 合并为正式 manifest,
# 然后重跑 stage7 预检. 模板由 preflight 脚本按所有 COMPLETE 比较目录生成,
# 因此天然包含新跑出的物种. 仅在 >=5 个 COMPLETE 物种后运行.
set -euo pipefail
root="D:/lab-task"
res="$root/04_WGDI/stage7_multisynteny/results"
tpl="$res/multisynteny_manifest_template.tsv"
manifest="$res/multisynteny_manifest.tsv"
py="/d/Anaconda3/envs/pced/python.exe"

[[ -s "$tpl" ]] || { echo "错误: 模板 $tpl 不存在或为空, 请先运行 preflight"; exit 1; }

# 先跑一次 preflight 刷新模板(让模板纳入最新 COMPLETE 物种)
( cd "$root" && MPLBACKEND=Agg "$py" "$root/04_WGDI/stage7_multisynteny/scripts/preflight_multisynteny.py" ) > /tmp/preflight_refresh.log 2>&1

rows=$(($(wc -l < "$tpl") - 1))
echo "模板物种数: $rows"
if [[ $rows -lt 5 ]]; then
  echo "错误: COMPLETE 物种不足 5 个($rows), 暂不更新 manifest"; exit 1
fi

# 备份正式 manifest 后用模板覆盖
if [[ -f "$manifest" ]]; then cp -f "$manifest" "$manifest.bak_补5物种前"; fi
cp -f "$tpl" "$manifest"
echo "已用模板更新正式 manifest (备份为 .bak_补5物种前)"

# 重跑 preflight 输出最终状态
( cd "$root" && MPLBACKEND=Agg "$py" "$root/04_WGDI/stage7_multisynteny/scripts/preflight_multisynteny.py" ) > /tmp/preflight_final.log 2>&1
echo "===== 最终预检结果 ====="
cat /tmp/preflight_final.log
"$py" -c "
import json
d=json.load(open(r'$res/stage7_preflight.json',encoding='utf-8'))
print('status:',d['status'])
print('comparison_counts:',d['comparison_counts'])
print('included_species:',d['included_species'])
for c in d['checks']:
    print(c['status'],'|',c['name'],'|',c['detail'][:80])
"
