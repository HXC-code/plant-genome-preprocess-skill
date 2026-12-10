#!/usr/bin/env bash
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
cd "$SCRIPT_DIR"
mkdir -p _wgdi_production
script="$SCRIPT_DIR/Run-WgdiProduction.ps1"
if command -v wslpath >/dev/null 2>&1; then
    win_script="$(wslpath -w "$script")"
else
    win_script="$(cd "$(dirname "$script")" && pwd -W)/$(basename "$script")"
fi
exec powershell.exe \
    -NoProfile \
    -ExecutionPolicy Bypass \
    -File "$win_script" \
    -AllComplete \
    -Threads 8
