#!/usr/bin/env bash

set -euo pipefail

script_dir="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd -P)"
project_root="$(cd "$script_dir/.." && pwd -P)"
source_dir="$project_root/Auto_wgdi/Ggl_base/Ggl_Gur"
if [[ ! -d "$source_dir" ]]; then
    source_dir="$project_root/Auto_wgdi/s2224_base/s2224_s2228"
fi
glabra_id="Ggl"
uralensis_id="Gur"
[[ -s "$source_dir/${glabra_id}.pep" ]] || glabra_id="s2224"
[[ -s "$source_dir/${uralensis_id}.pep" ]] || uralensis_id="s2228"
test_dir="$project_root/wsl_diamond_test"
diamond_bin="${DIAMOND:-/usr/local/bin/diamond}"

mkdir -p "$test_dir"
cd "$test_dir"
rm -f \
    wsl_Gur.dmnd \
    wsl_Ggl_vs_Gur.tsv \
    wsl_makedb.log \
    wsl_diamond_test.log

"$diamond_bin" makedb \
    --in "$source_dir/${uralensis_id}.pep" \
    --db wsl_Gur \
    --threads 4 \
    --log > wsl_makedb.log 2>&1

"$diamond_bin" blastp \
    --query "$source_dir/${glabra_id}.pep" \
    --db wsl_Gur \
    --out wsl_Ggl_vs_Gur.tsv \
    --outfmt 6 qseqid sseqid pident length mismatch gapopen qstart qend sstart send evalue bitscore \
    --evalue 1e-5 \
    --max-target-seqs 3 \
    --threads 4 \
    --comp-based-stats 0 \
    --more-sensitive > wsl_diamond_test.log 2>&1

db_bytes="$(stat -c %s wsl_Gur.dmnd)"
result_lines="$(wc -l < wsl_Ggl_vs_Gur.tsv)"
result_columns="$(awk -F $'\t' 'NR == 1 { print NF; exit }' wsl_Ggl_vs_Gur.tsv)"

echo "DIAMOND=$("$diamond_bin" version)"
echo "DB_BYTES=$db_bytes"
echo "RESULT_LINES=$result_lines"
echo "RESULT_COLUMNS=$result_columns"
head -n 3 wsl_Ggl_vs_Gur.tsv
