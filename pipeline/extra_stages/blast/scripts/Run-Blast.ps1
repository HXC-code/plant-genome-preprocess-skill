[CmdletBinding()]
param(
    [switch]$DryRun,
    [ValidateRange(1, 128)]
    [int]$Threads = 8
)

$ErrorActionPreference = "Stop"
. "D:\lab-task\00_START_HERE\Activate-PGCI.ps1"
$repo = $env:PGCI_WGDI_REPO

if ($DryRun) {
    Write-Host "BLAST repository: $repo"
    Write-Host "Threads: $Threads"
    exit 0
}

$bash = @(
    "D:\Git\bin\bash.exe",
    "C:\Program Files\Git\bin\bash.exe",
    "C:\Program Files (x86)\Git\bin\bash.exe"
) | Where-Object { Test-Path -LiteralPath $_ } | Select-Object -First 1
if (-not $bash) {
    throw "Git Bash not found."
}

Push-Location $repo
try {
    $env:BLAST_THREADS = [string]$Threads
    & $bash ".\1run_blast.sh"
    exit $LASTEXITCODE
}
finally {
    Pop-Location
}

