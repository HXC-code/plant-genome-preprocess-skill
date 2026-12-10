$ErrorActionPreference = "Stop"
$root = $PSScriptRoot
$batchRoot = Join-Path $root "_wgdi_production"
$completePath = Join-Path $batchRoot "BATCH_COMPLETE.txt"
if (Test-Path -LiteralPath $completePath -PathType Leaf) {
    exit 0
}

$activeRunner = @(
    Get-CimInstance Win32_Process -ErrorAction SilentlyContinue |
        Where-Object {
            $_.ProcessId -ne $PID -and
            $_.Name -in @("powershell.exe", "pwsh.exe") -and
            $_.CommandLine -match "Run-WgdiProduction\.ps1"
        }
)
if ($activeRunner.Count -gt 0) {
    exit 0
}

New-Item -ItemType Directory -Path $batchRoot -Force | Out-Null
$resumeLog = Join-Path $batchRoot "resume.log"
"[{0}] starting production resume" -f (Get-Date -Format "yyyy-MM-dd HH:mm:ss") |
    Add-Content -LiteralPath $resumeLog -Encoding utf8

$output = & "C:\Windows\System32\WindowsPowerShell\v1.0\powershell.exe" `
    -NoProfile `
    -ExecutionPolicy Bypass `
    -File (Join-Path $root "Run-WgdiProduction.ps1") `
    -AllComplete `
    -Threads 8 *>&1
$exitCode = $LASTEXITCODE
$output | Add-Content -LiteralPath $resumeLog -Encoding utf8
exit $exitCode
