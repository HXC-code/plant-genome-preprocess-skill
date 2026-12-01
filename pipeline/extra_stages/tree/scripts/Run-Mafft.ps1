[CmdletBinding(PositionalBinding = $false)]
param(
    [Parameter(Mandatory = $true, Position = 0)]
    [string]$InputPath,
    [Parameter(Mandatory = $true, Position = 1)]
    [string]$OutputPath
)

$ErrorActionPreference = "Stop"
$mafft = "D:\ProgramFiles\bioinfo\mafft-7.526\mafft-win\mafft.bat"
if (-not (Test-Path -LiteralPath $mafft)) {
    throw "MAFFT not found: $mafft"
}
& $mafft --auto --thread 8 $InputPath > $OutputPath

