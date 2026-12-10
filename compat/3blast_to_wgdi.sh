#!/usr/bin/env bash

set -euo pipefail
cd "$(dirname "$0")"

[[ -s folder_list.txt ]] || { echo "错误：folder_list.txt 不存在或为空。"; exit 1; }
mapfile -t species_ids < folder_list.txt

copied=0
already_there=0
missing=0

comparison_name() {
    if [[ "$1" == "$2" ]]; then
        printf '%s' "$1"
    else
        printf '%s_%s' "$1" "$2"
    fi
}

for base_id in "${species_ids[@]}"; do
    for target_id in "${species_ids[@]}"; do
        comparison="$(comparison_name "$base_id" "$target_id")"
        source_blast="Auto_pep/${base_id}_pep/${comparison}.blast"
        target_folder="Auto_wgdi/${base_id}_base/${comparison}"
        target_blast="$target_folder/${comparison}.blast"

        if [[ ! -d "$target_folder" ]]; then
            echo "错误：缺少目标文件夹：$target_folder"
            missing=$((missing + 1))
            continue
        fi
        if [[ -f "$source_blast" ]]; then
            if [[ -f "$target_blast" ]] && cmp -s "$source_blast" "$target_blast"; then
                echo "BLAST 已是最新，跳过：$base_id -> $target_id"
                already_there=$((already_there + 1))
                continue
            fi
            cp -f "$source_blast" "$target_blast"
            echo "已复制最新 BLAST：$base_id -> $target_id"
            copied=$((copied + 1))
            continue
        fi
        if [[ -f "$target_blast" ]]; then
            echo "源文件已归位，跳过：$base_id -> $target_id"
            already_there=$((already_there + 1))
            continue
        else
            echo "错误：缺少 BLAST 文件：$source_blast"
            missing=$((missing + 1))
            continue
        fi
    done
done

echo "BLAST 归位完成：复制 $copied 个，已存在 $already_there 个，缺失 $missing 个；Auto_pep 原始结果保留。"
[[ $missing -eq 0 ]]
