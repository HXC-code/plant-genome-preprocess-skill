#!/usr/bin/env bash
set -euo pipefail

cd /mnt/d/lab-task/02_PREPROCESS/wgdi_pipeline
mkdir -p _wgdi_production
exec powershell.exe \
    -NoProfile \
    -ExecutionPolicy Bypass \
    -File 'D:\lab-task\02_PREPROCESS\wgdi_pipeline\Run-WgdiProduction.ps1' \
    -AllComplete \
    -Threads 8
