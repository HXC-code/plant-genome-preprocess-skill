[CmdletBinding(PositionalBinding = $false)]
param(
    [Parameter(ValueFromRemainingArguments = $true)]
    [string[]]$WgdiArguments
)

$ErrorActionPreference = "Stop"
. "D:\lab-task\00_START_HERE\Activate-PGCI.ps1"
$bash = @(
    "D:\Git\bin\bash.exe",
    "C:\Program Files\Git\bin\bash.exe",
    "C:\Program Files (x86)\Git\bin\bash.exe"
) | Where-Object { Test-Path -LiteralPath $_ } | Select-Object -First 1
if (-not $bash) {
    throw "Git Bash not found."
}

$wrapper = Join-Path $env:PGCI_WGDI_REPO "bin\wgdi"
& $bash $wrapper @WgdiArguments
exit $LASTEXITCODE

