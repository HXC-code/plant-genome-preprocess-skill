[CmdletBinding(PositionalBinding = $false)]
param(
    [Parameter(Mandatory = $true, Position = 0)]
    [string]$AlignmentPath,
    [Parameter(ValueFromRemainingArguments = $true)]
    [string[]]$IqtreeArguments
)

$ErrorActionPreference = "Stop"
$iqtree = "D:\ProgramFiles\bioinfo\iqtree-3.1.4\iqtree-3.1.4-Windows\bin\iqtree3.exe"
if (-not (Test-Path -LiteralPath $iqtree)) {
    throw "IQ-TREE not found: $iqtree"
}
& $iqtree -s $AlignmentPath @IqtreeArguments

