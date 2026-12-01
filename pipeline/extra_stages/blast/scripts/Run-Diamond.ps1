[CmdletBinding()]
param(
    [switch]$Wsl,
    [switch]$DryRun,
    [ValidateRange(1, 128)]
    [int]$Threads = 8
)

$ErrorActionPreference = "Stop"
. "D:\lab-task\00_START_HERE\Activate-PGCI.ps1"
$repo = $env:PGCI_WGDI_REPO

if ($DryRun) {
    Write-Host "DIAMOND repository: $repo"
    Write-Host "Input: $repo\Auto_pep\db"
    Write-Host "Script: $repo\1run_diamond.sh"
    exit 0
}

if ($Wsl) {
    & (Join-Path $repo "run_wsl_diamond.ps1") -Threads $Threads
    exit $LASTEXITCODE
}

$bashCandidates = @(
    "D:\Git\bin\bash.exe",
    "C:\Program Files\Git\bin\bash.exe",
    "C:\Program Files (x86)\Git\bin\bash.exe"
)
$bash = $bashCandidates | Where-Object { Test-Path -LiteralPath $_ } | Select-Object -First 1
if (-not $bash) {
    throw "Git Bash not found. Use -Wsl or install Git for Windows."
}

Push-Location $repo
try {
    & $bash ".\1run_diamond.sh"
    exit $LASTEXITCODE
}
finally {
    Pop-Location
}

