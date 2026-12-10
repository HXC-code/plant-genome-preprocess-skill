[CmdletBinding()]
param(
    [string[]]$Codes = @(),
    [switch]$AllComplete,
    [switch]$DotplotOnly,
    [switch]$ForceDotplot,
    [int]$Threads = 8,
    [int]$SampleMilliseconds = 1500
)

$ErrorActionPreference = "Stop"
$ProjectRoot = $PSScriptRoot
$StatusTable = if ($env:WGDI_STATUS_TABLE) {
    $env:WGDI_STATUS_TABLE
} elseif (Test-Path -LiteralPath (Join-Path $ProjectRoot "..\..\01_data\resources\current_gap_jobs.tsv") -PathType Leaf) {
    Join-Path $ProjectRoot "..\..\01_data\resources\current_gap_jobs.tsv"
} else {
    Join-Path $ProjectRoot "..\..\01_DATA_DOWNLOAD\resources\current_gap_jobs.tsv"
}
$ExclusionTable = if ($env:WGDI_EXCLUDED_SPECIES) {
    $env:WGDI_EXCLUDED_SPECIES
} else {
    Join-Path $ProjectRoot "resources\wgdi_excluded_species.tsv"
}
$Bash = if ($env:WGDI_BASH) { $env:WGDI_BASH } elseif (Test-Path "D:\Git\usr\bin\bash.exe") { "D:\Git\usr\bin\bash.exe" } else { (Get-Command bash -ErrorAction SilentlyContinue).Source }
$Diamond = if ($env:DIAMOND) { $env:DIAMOND } elseif (Test-Path "D:\ProgramFiles\bioinfo\bin\diamond.exe") { "D:\ProgramFiles\bioinfo\bin\diamond.exe" } else { (Get-Command diamond -ErrorAction SilentlyContinue).Source }
$Python = if ($env:WGDI_PYTHON) { $env:WGDI_PYTHON } elseif (Test-Path "D:\Anaconda3\envs\pced\python.exe") { "D:\Anaconda3\envs\pced\python.exe" } else { (Get-Command python -ErrorAction SilentlyContinue).Source }
$PythonPath = Join-Path $ProjectRoot "code\src"
# 代码目录只放代码：比对与 WGDI 的工作目录放到 06_reports 下。
$WorkRoot = if ($env:WGDI_WORK_ROOT) {
    $env:WGDI_WORK_ROOT
} else {
    Join-Path $ProjectRoot "..\..\06_reports\wgdi_work"
}
$AutoPep = Join-Path $WorkRoot "Auto_pep"
$AutoWgdi = Join-Path $WorkRoot "Auto_wgdi"
$AnalysisRoot = if ($env:PREPARED_DATA_ROOT) { $env:PREPARED_DATA_ROOT } else { Join-Path $ProjectRoot "..\..\02_processed_data" }
$BatchRoot = Join-Path $WorkRoot "_wgdi_production"
$LogRoot = Join-Path $BatchRoot "logs"
$MetricPath = Join-Path $BatchRoot "wgdi_performance.tsv"
$MasterLog = Join-Path $BatchRoot "master.log"
$Priority = @("Tme", "Acc", "Ces")

# 点图标签：图上写完整拉丁名、属名缩成一个字母加点（如 O. sativa）。
# 文件名（blast/icl/ks 等）继续用缩写，避免改动已有工作目录。
$LatinLabels = @{}
$AbbrevTable = Join-Path $ProjectRoot "code\resources\species_abbreviations.tsv"
if (Test-Path -LiteralPath $AbbrevTable -PathType Leaf) {
    $rows = @(Import-Csv -LiteralPath $AbbrevTable -Delimiter "`t")
    foreach ($row in $rows) {
        $codeKey = ($row.abbreviation | Out-String).Trim()
        $latin = ($row.latin_name | Out-String).Trim()
        if ($codeKey -and $latin) {
            $parts = $latin -split "\s+"
            if ($parts.Count -ge 2) {
                $initial = $parts[0].Substring(0, 1).ToUpper()
                $rest = if ($parts.Count -gt 2) { " " + ($parts[2..($parts.Count - 1)] -join " ") } else { "" }
                $LatinLabels[$codeKey] = "${initial}. $($parts[1])$rest"
            } else {
                $LatinLabels[$codeKey] = $latin
            }
        }
    }
}

$folderList = Join-Path $ProjectRoot "folder_list.txt"
$speciesMap = Join-Path $ProjectRoot "species_map.tsv"
$statusTableUsable = Test-Path -LiteralPath $StatusTable -PathType Leaf
$fallbackUsable = $AllComplete -and (
    (Test-Path -LiteralPath $folderList -PathType Leaf) -or
    (Test-Path -LiteralPath $speciesMap -PathType Leaf)
)
if (-not $statusTableUsable -and -not $fallbackUsable) {
    throw "Required status table is missing: $StatusTable (or pass -AllComplete with folder_list.txt)"
}
foreach ($required in @($Bash, $Diamond, $Python, $ExclusionTable)) {
    if ([string]::IsNullOrWhiteSpace($required) -or -not (Test-Path -LiteralPath $required -PathType Leaf)) {
        throw "Required file is missing or unresolved: $required"
    }
}

New-Item -ItemType Directory -Path $AutoPep, $AutoWgdi, $BatchRoot, $LogRoot -Force | Out-Null
$script:RunnerLock = $null
# 锁重试 90 次 × 2 秒 = 最多等 180 秒：上一轮 wgdi 进程退出时句柄释放较慢，
# 只等 30 秒会让调度器把正常物种误判为 fail（exit 2）。
for ($lockTry = 1; $lockTry -le 90; $lockTry++) {
    try {
        $script:RunnerLock = [System.IO.File]::Open(
            (Join-Path $BatchRoot "runner.lock"),
            [System.IO.FileMode]::OpenOrCreate,
            [System.IO.FileAccess]::ReadWrite,
            [System.IO.FileShare]::None
        )
        break
    } catch {
        Start-Sleep -Seconds 2
    }
}
if ($null -eq $script:RunnerLock) {
    Write-Host "Another Run-WgdiProduction.ps1 process is already active."
    exit 2
}
$env:PYTHONPATH = if ($env:PYTHONPATH) {
    "$PythonPath;$env:PYTHONPATH"
} else {
    $PythonPath
}

function Write-ProgressLog {
    param([string]$Message)
    $line = "[{0}] {1}" -f (Get-Date -Format "yyyy-MM-dd HH:mm:ss"), $Message
    Write-Host $line
    Add-Content -LiteralPath $MasterLog -Value $line -Encoding utf8
}

function Write-Metric {
    param(
        [string]$Code,
        [string]$Stage,
        [double]$WallSeconds,
        [int]$ExitCode,
        [double]$PeakJobMemoryMB,
        [double]$MinAvailableMB,
        [double]$PeakPagingPercent,
        [string]$Status,
        [string]$Detail
    )
    [pscustomobject]@{
        code = $Code
        stage = $Stage
        finished_at = (Get-Date).ToString("o")
        wall_seconds = [math]::Round($WallSeconds, 3)
        exit_code = $ExitCode
        peak_job_working_set_mb = [math]::Round($PeakJobMemoryMB, 1)
        min_available_mb = [math]::Round($MinAvailableMB, 1)
        peak_paging_percent = [math]::Round($PeakPagingPercent, 1)
        status = $Status
        detail = $Detail
    } | Export-Csv -LiteralPath $MetricPath -Delimiter "`t" -NoTypeInformation -Append -Encoding utf8
}

function Invoke-MeasuredCommand {
    param(
        [string]$Code,
        [string]$Stage,
        [string[]]$Command,
        [string]$WorkingDirectory,
        [string]$LogPrefix
    )

    $stdout = "$LogPrefix.stdout.log"
    $stderr = "$LogPrefix.stderr.log"
    $baselineIds = @{}
    try {
        Get-Process -ErrorAction SilentlyContinue | ForEach-Object { $baselineIds[$_.Id] = $true }
    } catch {
        # Transient Win32 console-handle errors can occur when a child exits.
    }
    $baselineIdsText = ($baselineIds.Keys -join ",")
    $stopFile = Join-Path $BatchRoot ("sample-stop-{0}.tmp" -f [guid]::NewGuid().ToString("N"))
    $sampler = Start-Job -ScriptBlock {
        param($BaselineIdsText, $StopFile, $IntervalMilliseconds)
        $baselineIds = @{}
        foreach ($id in ($BaselineIdsText -split ",")) {
            if ($id) {
                $baselineIds[[int]$id] = $true
            }
        }
        $peakMemory = 0.0
        $minAvailable = [double]::MaxValue
        $peakPaging = 0.0
        while (-not (Test-Path -LiteralPath $StopFile -PathType Leaf)) {
            $newProcesses = @()
            try {
                $newProcesses = @(
                    Get-Process -ErrorAction SilentlyContinue |
                        Where-Object {
                            -not $baselineIds.ContainsKey($_.Id) -and
                            $_.ProcessName -match "^(python|python3|diamond|muscle|muscle5|yn00|pal2nal|perl|bash|cmd)$"
                        }
                )
            } catch {
                # Ignore transient console-handle enumeration errors.
            }
            $workingSet = ($newProcesses | Measure-Object WorkingSet64 -Sum).Sum
            if ($null -ne $workingSet -and $workingSet -gt $peakMemory) {
                $peakMemory = [double]$workingSet
            }
            try {
                $samples = @(
                    (Get-Counter -Counter @(
                        "\Memory\Available MBytes",
                        "\Paging File(_Total)\% Usage"
                    ) -ErrorAction Stop).CounterSamples
                )
                $available = $samples |
                    Where-Object { $_.Path -match "available mbytes" } |
                    Select-Object -First 1
                $paging = $samples |
                    Where-Object { $_.Path -match "paging file" } |
                    Select-Object -First 1
                if ($null -ne $available -and $available.CookedValue -lt $minAvailable) {
                    $minAvailable = [double]$available.CookedValue
                }
                if ($null -ne $paging -and $paging.CookedValue -gt $peakPaging) {
                    $peakPaging = [double]$paging.CookedValue
                }
            } catch {
                # Resource counters are diagnostic only.
            }
            Start-Sleep -Milliseconds $IntervalMilliseconds
        }
        if ($minAvailable -eq [double]::MaxValue) {
            $minAvailable = 0.0
        }
        [pscustomobject]@{
            PeakJobMemoryMB = [double]($peakMemory / 1MB)
            MinAvailableMB = [double]$minAvailable
            PeakPagingPercent = [double]$peakPaging
        }
    } -ArgumentList $baselineIdsText, $stopFile, $SampleMilliseconds

    Start-Sleep -Milliseconds 250
    $watch = [System.Diagnostics.Stopwatch]::StartNew()
    Push-Location -LiteralPath $WorkingDirectory
    $savedErrorAction = $ErrorActionPreference
    try {
        $ErrorActionPreference = "Continue"
        $executable = $Command[0]
        $arguments = if ($Command.Count -gt 1) { $Command[1..($Command.Count - 1)] } else { @() }
        & $executable @arguments 1> $stdout 2> $stderr
        $exitCode = [int]$LASTEXITCODE
    } finally {
        $ErrorActionPreference = $savedErrorAction
        Pop-Location
        $watch.Stop()
        New-Item -ItemType File -Path $stopFile -Force | Out-Null
    }
    $sample = Receive-Job -Job $sampler -Wait
    Remove-Job -Job $sampler -Force
    Remove-Item -LiteralPath $stopFile -Force -ErrorAction SilentlyContinue
    return [pscustomobject]@{
        ExitCode = $exitCode
        WallSeconds = [double]$watch.Elapsed.TotalSeconds
        PeakJobMemoryMB = [double]$sample.PeakJobMemoryMB
        MinAvailableMB = [double]$sample.MinAvailableMB
        PeakPagingPercent = [double]$sample.PeakPagingPercent
        Stdout = $stdout
        Stderr = $stderr
    }
}

function Test-CompleteResult {
    param([string]$Code)
    $folder = Join-Path $AutoWgdi ("{0}_base\{0}" -f $Code)
    $prefix = $Code
    $required = if ($DotplotOnly) {
        @("$prefix.png")
    } else {
        @(
            "$prefix.png",
            "$prefix.icl",
            "$prefix.ks",
            "$prefix.bi.csv",
            "$prefix.bi.c.csv",
            "$prefix.bk.png",
            "$prefix.kp.png",
            "$prefix.pf.png"
        )
    }
    $missing = @(
        $required | Where-Object {
            $path = Join-Path $folder $_
            -not (Test-Path -LiteralPath $path -PathType Leaf) -or
            (Get-Item -LiteralPath $path).Length -eq 0
        }
    )
    if ($missing.Count -gt 0) {
        return [pscustomobject]@{ Complete = $false; Detail = "missing: $($missing -join ',')" }
    }
    if ($DotplotOnly) {
        return [pscustomobject]@{ Complete = $true; Detail = "dotplot present" }
    }

    $savedErrorAction = $ErrorActionPreference
    try {
        $ErrorActionPreference = "Continue"
        $checkOutput = & $Python -m pgci_preprocess check-wgdi-outputs `
            --folder $folder `
            --prefix $prefix 2>&1
        $checkExit = [int]$LASTEXITCODE
    } finally {
        $ErrorActionPreference = $savedErrorAction
    }
    if ($checkExit -ne 0) {
        return [pscustomobject]@{
            Complete = $false
            Detail = "integrity check failed: $($checkOutput -join ' ')"
        }
    }
    return [pscustomobject]@{ Complete = $true; Detail = "8 outputs present; integrity PASS" }
}

function New-WgdiConfig {
    param([string]$Code)
    # 图上用拉丁名；查不到就退回缩写。
    $Label = if ($LatinLabels.ContainsKey($Code)) { $LatinLabels[$Code] } else { $Code }
    # Ks 图标题由 matplotlib 画，需要 mathtext 才能斜体：$\mathit{A.\ konjac}$
    $Title = '$' + '\mathit{' + ($Label -replace ' ', '\ ') + '}' + '$'
    $folder = Join-Path $AutoWgdi ("{0}_base\{0}" -f $Code)
    New-Item -ItemType Directory -Path $folder -Force | Out-Null
    $runPath = Join-Path $folder "run.sh"
    $configPath = Join-Path $folder "total.conf"
    # 老目录里可能躺着没有串联重复过滤的 run.sh / total.conf（只在缺失时才写，
    # 于是一直沿用旧模板）。这里改成“缺过滤就重写”，内容本身就是权威模板。
    $runStale = $true
    if (Test-Path -LiteralPath $runPath -PathType Leaf) {
        $runText = Get-Content -LiteralPath $runPath -Raw -ErrorAction SilentlyContinue
        $runStale = ($runText -notmatch '--remove-tandem') -or ($runText -notmatch 'filter_tandem\.py')
        if ($runStale) {
            Write-Host "[config] 升级 run.sh（补串联重复过滤）：$folder"
        }
    }
    if ($runStale) {
        $runScript = @"
#!/usr/bin/env bash
set -euo pipefail
export MPLBACKEND=Agg
mkdir -p .wgdi_steps
WGDI_ENTRY=/d/lab-task/03_code/pipeline/bin/wgdi
WGDI_CMD=(bash "`$WGDI_ENTRY")
WGDI_TANDEM_ARGS=(--remove-tandem)
run_stage() {
    local stage_name="`$1"
    local output_file="`$2"
    shift 2
    local marker=".wgdi_steps/`${stage_name}.done"
    if [[ -f "`$marker" && -s "`$output_file" ]]; then
        echo "skip completed stage: `$stage_name"
        return 0
    fi
    "`$@"
    [[ -f "`$output_file" ]] || {
        echo "stage produced no output: `$stage_name -> `$output_file" >&2
        return 1
    }
    touch "`$marker"
}
run_stage dotplot "$Code.png" "`${WGDI_CMD[@]}" -d total.conf
run_stage collinearity "$Code.icl" "`${WGDI_CMD[@]}" -icl total.conf
run_stage ks "$Code.ks" "`${WGDI_CMD[@]}" -ks total.conf
run_stage blockinfo "$Code.bi.csv" "`${WGDI_CMD[@]}" -bi total.conf
run_stage tandem "$Code.bi.tf.csv" "`${WGDI_PYTHON:-python}" "/d/lab-task/03_code/pipeline/code/tools/filter_tandem.py" "$Code.bi.csv" "$Code.bi.tf.csv" --min-length "`${WGDI_MIN_BLOCK:-0}"
run_stage correspondence "$Code.bi.c.csv" "`${WGDI_CMD[@]}" "`${WGDI_TANDEM_ARGS[@]}" -c total.conf
run_stage blockks "$Code.bk.png" "`${WGDI_CMD[@]}" "`${WGDI_TANDEM_ARGS[@]}" -bk total.conf
run_stage kspeaks "$Code.kp.png" "`${WGDI_CMD[@]}" "`${WGDI_TANDEM_ARGS[@]}" -kp total.conf
run_stage peaksfit "$Code.pf.png" "`${WGDI_CMD[@]}" -pf total.conf
"@
        $utf8NoBom = New-Object System.Text.UTF8Encoding($false)
        [System.IO.File]::WriteAllText(
            $runPath,
            $runScript.Replace("`r`n", "`n").Replace("`r", "`n"),
            $utf8NoBom
        )
        & $Bash -lc "chmod +x '$($runPath.Replace('\', '/'))'"
    }

    $confStale = $true
    if (Test-Path -LiteralPath $configPath -PathType Leaf) {
        $confText = Get-Content -LiteralPath $configPath -Raw -ErrorAction SilentlyContinue
        $confStale = ($confText -notmatch '(?m)^tandem\s*=') -or ($confText -notmatch 'bi\.tf\.csv')
        if ($confStale) {
            Write-Host "[config] 升级 total.conf（补 tandem=false / 过滤后 blockinfo）：$folder"
        }
    }
    if ($confStale) {
        $config = @"
[dotplot]
blast = ${Code}.blast
gff1 = $Code.new.gff
gff2 = $Code.new.gff
lens1 = $Code.lens
lens2 = $Code.lens
genome1_name = $Label
genome2_name = $Label
multiple = 1
score = 100
evalue = 1e-5
repeat_number = 10
position = order
blast_reverse = false
ancestor_left = none
ancestor_top = none
markersize = 0.5
figsize = 10,10
savefig = $Code.png

[collinearity]
blast = ${Code}.blast
gff1 = $Code.new.gff
gff2 = $Code.new.gff
lens1 = $Code.lens
lens2 = $Code.lens
blast_reverse = false
multiple = 1
process = $Threads
evalue = 1e-5
score = 100
grading = 50,25,10
mg = 25,25
pvalue = 1
repeat_number = 10
position = order
savefile = $Code.icl

[ks]
cds_file = $Code.cds
pep_file = $Code.pep
align_software = muscle
pairs_file = $Code.icl
ks_file = $Code.ks

[blockinfo]
blast = ${Code}.blast
gff1 = $Code.new.gff
gff2 = $Code.new.gff
lens1 = $Code.lens
lens2 = $Code.lens
collinearity = $Code.icl
score = 100
evalue = 1e-5
repeat_number = 20
position = order
ks = $Code.ks
ks_col = ks_NG86
savefile = $Code.bi.csv

[correspondence]
blockinfo = $Code.bi.csv
lens1 = $Code.lens
lens2 = $Code.lens
tandem = false
tandem_length = 200
pvalue = 0.2
block_length = 5
tandem_ratio = 0.5
multiple = 1
homo = -1,1
savefile = $Code.bi.c.csv

[blockks]
lens1 = $Code.lens
lens2 = $Code.lens
genome1_name = $Label
genome2_name = $Label
blockinfo = $Code.bi.csv
pvalue = 0.2
tandem = false
tandem_length = 200
markersize = 1
area = 0,2
block_length = 5
figsize = 8,8
savefig = $Code.bk.png

[kspeaks]
blockinfo = $Code.bi.csv
pvalue = 0.2
tandem = false
block_length = 5
ks_area = 0,10
multiple = 1
homo = 0,1
fontsize = 9
area = 0,3
figsize = 10,6.18
savefig = $Code.kp.png
savefile = $Code.kp

[peaksfit]
blockinfo = $Code.bi.tf.csv
mode = median
bins_number = 200
ks_area = 0,10
fontsize = 9
area = 0,3
figsize = 10,6.18
shadow = true
savefig = $Code.pf.png

[ksfigure]
ksfit = ks_fit_result.csv
labelfontsize = 15
legendfontsize = 15
xlabel = none
ylabel = none
title = $Title
area = 0,2
figsize = 10,6.18
shadow = false
savefig = $Code.kf.png
"@
        [System.IO.File]::WriteAllText(
            $configPath,
            $config.Replace("`r`n", "`n").Replace("`r", "`n"),
            $utf8NoBom
        )
    }
    return $folder
}

function Resolve-AnalysisDir {
    param([string]$Code)
    $direct = Join-Path $AnalysisRoot $Code
    if (Test-Path -LiteralPath $direct -PathType Container) { return $direct }
    foreach ($orderDir in (Get-ChildItem -LiteralPath $AnalysisRoot -Directory -ErrorAction SilentlyContinue)) {
        $nested = Join-Path $orderDir.FullName $Code
        if (Test-Path -LiteralPath $nested -PathType Container) { return $nested }
    }
    return $direct
}

function Prepare-SelfComparison {
    param([string]$Code)
    $analysis = Resolve-AnalysisDir $Code
    if (-not (Test-Path -LiteralPath $analysis -PathType Container)) {
        $nested = Get-ChildItem -LiteralPath $AnalysisRoot -Directory -ErrorAction SilentlyContinue |
            ForEach-Object { Join-Path $_.FullName $Code } |
            Where-Object { Test-Path -LiteralPath $_ -PathType Container } |
            Select-Object -First 1
        if ($nested) {
            $analysis = $nested
        }
    }
    foreach ($name in @("$Code.pep", "$Code.cds", "$Code.new.gff", "$Code.lens")) {
        $source = Join-Path $analysis $name
        if (-not (Test-Path -LiteralPath $source -PathType Leaf)) {
            throw "Missing analysis input for ${Code}: $source"
        }
    }
    $folder = New-WgdiConfig $Code
    foreach ($name in @("$Code.pep", "$Code.cds", "$Code.new.gff", "$Code.lens")) {
        $source = Join-Path $analysis $name
        $target = Join-Path $folder $name
        $needsCopy = -not (Test-Path -LiteralPath $target -PathType Leaf)
        if (-not $needsCopy) {
            $sourceItem = Get-Item -LiteralPath $source
            $targetItem = Get-Item -LiteralPath $target
            $needsCopy = ($sourceItem.Length -ne $targetItem.Length) -or
                ($sourceItem.LastWriteTimeUtc -gt $targetItem.LastWriteTimeUtc)
        }
        if ($needsCopy) {
            Copy-Item -LiteralPath $source -Destination $target -Force
        }
    }
    return $folder
}

function Ensure-SelfDiamond {
    param([string]$Code, [string]$Folder, [string]$PepPath)
    $blast = Join-Path $Folder "${Code}.blast"
    $pepItem = Get-Item -LiteralPath $PepPath
    if ((Test-Path -LiteralPath $blast -PathType Leaf) -and (Get-Item -LiteralPath $blast).Length -gt 0) {
        if ((Get-Item -LiteralPath $blast).LastWriteTimeUtc -ge $pepItem.LastWriteTimeUtc) {
            return [pscustomobject]@{ Skipped = $true; Detail = "existing self-alignment: $blast" }
        }
    }

    $sourceBlast = Join-Path $AutoPep ("{0}_pep\{0}.blast" -f $Code)
    if ((Test-Path -LiteralPath $sourceBlast -PathType Leaf) -and (Get-Item -LiteralPath $sourceBlast).Length -gt 0) {
        if ((Get-Item -LiteralPath $sourceBlast).LastWriteTimeUtc -ge $pepItem.LastWriteTimeUtc) {
            Copy-Item -LiteralPath $sourceBlast -Destination $blast -Force
            return [pscustomobject]@{ Skipped = $true; Detail = "copied existing self-alignment: $sourceBlast" }
        }
    }

    $logDir = Join-Path $LogRoot $Code
    New-Item -ItemType Directory -Path $logDir -Force | Out-Null
    $db = Join-Path $AutoPep ("db\{0}" -f $Code)
    $dbFile = "$db.dmnd"
    $needDb = -not (Test-Path -LiteralPath $dbFile -PathType Leaf)
    if (-not $needDb -and (Get-Item -LiteralPath $dbFile).LastWriteTimeUtc -lt $pepItem.LastWriteTimeUtc) {
        $needDb = $true
    }
    if ($needDb) {
        $mk = Invoke-MeasuredCommand `
            -Code $Code `
            -Stage "diamond_makedb" `
            -Command @($Diamond, "makedb", "--in", $PepPath, "--db", $db, "--threads", "$Threads", "--log") `
            -WorkingDirectory $ProjectRoot `
            -LogPrefix (Join-Path $logDir "diamond_makedb")
        Write-Metric $Code "diamond_makedb" $mk.WallSeconds $mk.ExitCode `
            $mk.PeakJobMemoryMB $mk.MinAvailableMB $mk.PeakPagingPercent `
            $(if ($mk.ExitCode -eq 0) { "PASS" } else { "FAIL" }) `
            "threads=$Threads"
        if ($mk.ExitCode -ne 0) {
            throw "DIAMOND makedb failed for $Code; see $($mk.Stderr)"
        }
    }

    $partial = "$blast.part"
    if (Test-Path -LiteralPath $partial -PathType Leaf) {
        Remove-Item -LiteralPath $partial -Force
    }
    $run = Invoke-MeasuredCommand `
        -Code $Code `
        -Stage "diamond_self" `
        -Command @(
            $Diamond,
            "blastp",
            "--query", $PepPath,
            "--db", $db,
            "--out", $partial,
            "--outfmt", "6", "qseqid", "sseqid", "pident", "length", "mismatch",
            "gapopen", "qstart", "qend", "sstart", "send", "evalue", "bitscore",
            "--evalue", "1e-5",
            "--max-target-seqs", "20",
            "--threads", "$Threads",
            "--block-size", "4",
            "--comp-based-stats", "0",
            "--very-sensitive"
        ) `
        -WorkingDirectory $ProjectRoot `
        -LogPrefix (Join-Path $logDir "diamond_self")
    $size = if (Test-Path -LiteralPath $partial -PathType Leaf) {
        (Get-Item -LiteralPath $partial).Length
    } else {
        0
    }
    $status = if ($run.ExitCode -eq 0 -and $size -gt 0) { "PASS" } else { "FAIL" }
    Write-Metric $Code "diamond_self" $run.WallSeconds $run.ExitCode `
        $run.PeakJobMemoryMB $run.MinAvailableMB $run.PeakPagingPercent `
        $status "threads=$Threads; very-sensitive; max-target-seqs=20; output_bytes=$size"
    if ($status -ne "PASS") {
        throw "DIAMOND self-alignment failed for $Code; see $($run.Stderr)"
    }
    Move-Item -LiteralPath $partial -Destination $blast -Force
    New-Item -ItemType Directory -Path (Split-Path $sourceBlast -Parent) -Force | Out-Null
    Copy-Item -LiteralPath $blast -Destination $sourceBlast -Force
    return [pscustomobject]@{ Skipped = $false; Detail = "DIAMOND self-alignment complete: $blast" }
}

if ($statusTableUsable) {
    $statusRows = @(Import-Csv -LiteralPath $StatusTable -Delimiter "`t")
} else {
    $mapPath = Join-Path $ProjectRoot "species_map.tsv"
    $source = if (Test-Path -LiteralPath $mapPath -PathType Leaf) { $mapPath } else { $folderList }
    $statusRows = @(
        Get-Content -LiteralPath $source |
            Where-Object { $_.Trim() } |
            ForEach-Object {
                $code = ($_.Trim() -split "`t")[0].Trim()
                if ($code) { [pscustomobject]@{ code = $code; status = "complete" } }
            }
    )
}
$completeRows = @($statusRows | Where-Object { $_.status -eq "complete" })
$excludedCodes = @(
    Import-Csv -LiteralPath $ExclusionTable -Delimiter "`t" |
        ForEach-Object { $_.code.Trim() }
)
$completeCodes = @(
    $completeRows |
        ForEach-Object { $_.species_code.Trim() } |
        Where-Object { $_ -and $_ -notin $excludedCodes } |
        Select-Object -Unique
)

if ($AllComplete) {
    $requested = $completeCodes
} elseif ($Codes.Count -gt 0) {
    $requested = @(
        $Codes |
            ForEach-Object { $_ -split "," } |
            ForEach-Object { $_.Trim() } |
            Where-Object { $_ }
    )
} else {
    throw "Pass -Codes or -AllComplete."
}

if ($AllComplete) {
    $unknown = @($requested | Where-Object { $_ -notin $completeCodes })
    if ($unknown.Count -gt 0) {
        throw "Codes are not complete or are explicitly excluded: $($unknown -join ', ')"
    }
}
$requested = @($requested | Select-Object -Unique)
$ordered = @(
    $Priority | Where-Object { $_ -in $requested }
    $requested | Where-Object { $_ -notin $Priority } | Sort-Object
)
if ($allComplete -and $ordered.Count -ne $completeCodes.Count) {
    throw "Expected $($completeCodes.Count) complete usable codes, resolved $($ordered.Count)."
}

Write-ProgressLog "Batch start: requested=$($ordered.Count), threads=$Threads, sample_ms=$SampleMilliseconds"
$failures = New-Object System.Collections.Generic.List[string]
$blocked = New-Object System.Collections.Generic.List[string]
foreach ($code in $ordered) {
    $folder = Join-Path $AutoWgdi ("{0}_base\{0}" -f $code)
    $blockedMarker = Join-Path $folder "ANALYSIS_BLOCKED.txt"
    if (Test-Path -LiteralPath $blockedMarker -PathType Leaf) {
        $blockedDetail = (Get-Content -LiteralPath $blockedMarker -Raw).Trim()
        Write-ProgressLog "$code | SKIP_BLOCKED | $blockedDetail"
        Write-Metric $code "wgdi" 0 0 0 0 0 "SKIPPED_BLOCKED" $blockedDetail
        $blocked.Add($code)
        continue
    }
    $precheck = if ($ForceDotplot) {
        [pscustomobject]@{ Complete = $false; Detail = "forced dotplot regeneration" }
    } else {
        Test-CompleteResult $code
    }
    if ($precheck.Complete) {
        Write-ProgressLog "$code | SKIP | $($precheck.Detail)"
        Write-Metric $code "wgdi" 0 0 0 0 0 "SKIPPED_COMPLETE" $precheck.Detail
        continue
    }

    try {
        Write-ProgressLog "$code | START"
        $folder = Prepare-SelfComparison $code
        $pepPath = Join-Path $folder "$code.pep"
        $alignment = Ensure-SelfDiamond -Code $code -Folder $folder -PepPath $pepPath
        Write-ProgressLog "$code | DIAMOND | $($alignment.Detail)"

        $logDir = Join-Path $LogRoot $code
        New-Item -ItemType Directory -Path $logDir -Force | Out-Null
        if ($DotplotOnly) {
            $wgdi = Invoke-MeasuredCommand `
                -Code $code `
                -Stage "wgdi_dotplot" `
                -Command @($Bash, "-lc", "export MPLBACKEND=Agg; exec bash /d/lab-task/03_code/pipeline/bin/wgdi -d total.conf") `
                -WorkingDirectory $folder `
                -LogPrefix (Join-Path $logDir "wgdi")
        } else {
            $wgdi = Invoke-MeasuredCommand `
                -Code $code `
                -Stage "wgdi" `
                -Command @($Bash, "-lc", "exec bash run.sh") `
                -WorkingDirectory $folder `
                -LogPrefix (Join-Path $logDir "wgdi")
        }
        $check = Test-CompleteResult $code
        $iclPath = Join-Path $folder "$code.icl"
        $noCollinearity = if ($DotplotOnly) {
            $false
        } else {
            (
                $wgdi.ExitCode -ne 0 -and
                (-not (Test-Path -LiteralPath $iclPath -PathType Leaf) -or (Get-Item -LiteralPath $iclPath).Length -eq 0)
            )
        }
        $status = if ($wgdi.ExitCode -eq 0 -and $check.Complete) {
            "PASS"
        } elseif ($noCollinearity) {
            "BLOCKED_NO_COLLINEARITY"
        } else {
            "FAIL"
        }
        Write-Metric $code "wgdi" $wgdi.WallSeconds $wgdi.ExitCode `
            $wgdi.PeakJobMemoryMB $wgdi.MinAvailableMB $wgdi.PeakPagingPercent `
            $status $check.Detail

        if ($status -eq "PASS") {
            New-Item -ItemType File -Path (Join-Path $folder ".wgdi.done") -Force | Out-Null
            if ($DotplotOnly) {
                $stepDir = Join-Path $folder ".wgdi_steps"
                New-Item -ItemType Directory -Path $stepDir -Force | Out-Null
                New-Item -ItemType File -Path (Join-Path $stepDir "dotplot.done") -Force | Out-Null
            }
            Write-ProgressLog "$code | PASS | $($check.Detail)"
        } elseif ($status -eq "BLOCKED_NO_COLLINEARITY") {
            $reason = "blocked_no_valid_collinearity: WGDI produced no non-empty collinearity blocks under the current parameters. Review assembly fragmentation/annotation quality before changing parameters."
            Set-Content -LiteralPath (Join-Path $folder "ANALYSIS_BLOCKED.txt") -Value $reason -Encoding utf8
            Write-ProgressLog "$code | BLOCKED | $reason"
        } else {
            $failures.Add($code)
            Write-ProgressLog "$code | FAIL | exit=$($wgdi.ExitCode); $($check.Detail)"
            Set-Content -LiteralPath (Join-Path $folder "missing_outputs.txt") -Value $check.Detail -Encoding utf8
        }
    } catch {
        $failures.Add($code)
        $detail = ($_ | Out-String).Trim()
        Write-ProgressLog "$code | ERROR | $detail"
        Write-Metric $code "batch" 0 1 0 0 0 "ERROR" $detail
    }
}

$summary = "Batch finish: requested=$($ordered.Count), failures=$($failures.Count), blocked=$($blocked.Count)"
if ($failures.Count -gt 0) {
    $summary += ", failed=$($failures -join ',')"
}
if ($blocked.Count -gt 0) {
    $summary += ", blocked=$($blocked -join ',')"
}
Write-ProgressLog $summary
if ($failures.Count -gt 0 -or $blocked.Count -gt 0) {
    $partialPath = Join-Path $BatchRoot "BATCH_PARTIAL.txt"
    Set-Content -LiteralPath $partialPath -Value $summary -Encoding utf8
    Write-ProgressLog "Batch partial marker written: $partialPath"
    exit 1
}
$completePath = Join-Path $BatchRoot "BATCH_COMPLETE.txt"
Set-Content -LiteralPath $completePath -Value $summary -Encoding utf8
Write-ProgressLog "Batch completion marker written: $completePath"
exit 0
