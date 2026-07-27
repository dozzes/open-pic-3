param(
    [string]$OpenPic = "",
    [string]$Stamp = (Get-Date -Format "yyyyMMdd_HHmmss"),
    [string[]]$Case,
    [int]$TimeSteps = 2,
    [double]$BreakTimes = 0.8,
    [int]$CloudPartsOnStep = 3,
    [int]$BackgrPartsOnStep = 1,
    [double]$H_R0 = 4.0,
    [switch]$KeepArtifacts
)

Set-StrictMode -Version Latest
$ErrorActionPreference = "Stop"

. (Join-Path $PSScriptRoot "lib\OpenPicTools.ps1")

$RepoRoot = (Resolve-Path -LiteralPath (Join-Path $PSScriptRoot "..")).Path
$Measure = Join-Path $RepoRoot "tools\Measure-GridMetrics.ps1"

if ([string]::IsNullOrWhiteSpace($OpenPic)) {
    $candidates = @(
        (Join-Path $RepoRoot "build-tests\bin\Release\open-pic.exe"),
        (Join-Path $RepoRoot "build\bin\Release\open-pic.exe")
    )
    $OpenPic = ($candidates | Where-Object { Test-Path -LiteralPath $_ } | Select-Object -First 1)
}

if ([string]::IsNullOrWhiteSpace($OpenPic) -or -not (Test-Path -LiteralPath $OpenPic)) {
    throw "open-pic.exe not found. Pass -OpenPic or build the project first."
}

$allCases = @(
    [pscustomobject]@{
        Name = "uniform-equilibrium"
        Main = "sim\tasks\04_VERIFICATION\UNIFORM_EQUILIBRIUM\main.lua"
        Expectation = "UniformEquilibrium"
    },
    [pscustomobject]@{
        Name = "uniform-equilibrium-ngp"
        Main = "sim\tasks\04_VERIFICATION\UNIFORM_EQUILIBRIUM_NGP\main.lua"
        Expectation = "UniformEquilibrium"
    },
    [pscustomobject]@{
        Name = "uniform-equilibrium-tsc"
        Main = "sim\tasks\04_VERIFICATION\UNIFORM_EQUILIBRIUM_TSC\main.lua"
        Expectation = "UniformEquilibrium"
    },
    [pscustomobject]@{
        Name = "linear-alfven"
        Main = "sim\tasks\04_VERIFICATION\LINEAR_ALFVEN\main.lua"
        Expectation = "None"
    },
    [pscustomobject]@{
        Name = "linear-magnetosonic"
        Main = "sim\tasks\04_VERIFICATION\LINEAR_MAGNETOSONIC\main.lua"
        Expectation = "None"
    },
    # DivB tolerances are provisional until calibrated against reference runs.
    [pscustomobject]@{
        Name = "field-loop-divb"
        Main = "sim\tasks\04_VERIFICATION\FIELD_LOOP_DIVB\main.lua"
        Expectation = "DivB"
        DivBTolerance = 1e-3
    },
    [pscustomobject]@{
        Name = "orszag-tang-2d"
        Main = "sim\tasks\04_VERIFICATION\ORSZAG_TANG_2D\main.lua"
        Expectation = "DivB"
        DivBTolerance = 1e-3
    },
    [pscustomobject]@{
        Name = "magnetized-cloud-expansion"
        Main = "sim\tasks\01_BASELINE\MA2_D44_UNIF_COLD_LOWRES\main.lua"
        Expectation = "None"
    },
    [pscustomobject]@{
        Name = "pstd-baseline-smoke"
        Main = "sim\tasks\01_BASELINE\MA2_D44_UNIF_COLD_PSTD\main.lua"
        Expectation = "None"
        MaxTimeSteps = 1
    },
    [pscustomobject]@{
        Name = "background-flow-dipole"
        Main = "sim\tasks\03_DIPOLE\MA15_D0P8_DIP_EQUAT_COLD_BG7P3\main.lua"
        Expectation = "None"
    }
)

if ($Case -and $Case.Count -gt 0) {
    $caseNames = @($Case | ForEach-Object { $_ -split "," } | ForEach-Object { $_.Trim() } | Where-Object { $_.Length -gt 0 })
    $availableNames = @($allCases | ForEach-Object { $_.Name })
    $wanted = [System.Collections.Generic.HashSet[string]]::new([string[]]$caseNames, [System.StringComparer]::OrdinalIgnoreCase)
    $allCases = @($allCases | Where-Object { $wanted.Contains($_.Name) })
    if ($allCases.Count -eq 0) {
        throw "No requested cases matched. Available: $($availableNames -join ', ')"
    }
}

function Copy-TaskForRun {
    param(
        [string]$SourceMain,
        [string]$TargetDir,
        [bool]$ShortRun,
        [int]$CaseTimeSteps
    )

    New-Item -ItemType Directory -Force -Path $TargetDir | Out-Null
    $sourceDir = Split-Path -Parent $SourceMain
    Get-ChildItem -LiteralPath $sourceDir -File | ForEach-Object {
        Copy-Item -LiteralPath $_.FullName -Destination (Join-Path $TargetDir $_.Name) -Force
    }

    if ($ShortRun) {
        $targetMain = Join-Path $TargetDir "main.lua"
        $taskName = Split-Path -Leaf $sourceDir
        $content = Get-Content -LiteralPath $targetMain -Raw

        $content = Set-LuaAssignment -Content $content -Name "break_times" -Value "$BreakTimes" -SourceName $taskName
        $content = Set-LuaAssignment -Content $content -Name "h_R0" -Value "$H_R0" -SourceName $taskName
        $content = Set-LuaAssignment -Content $content -Name "cloud_parts_on_step" -Value "$CloudPartsOnStep" -SourceName $taskName
        $content = Set-LuaAssignment -Content $content -Name "backgr_parts_on_step" -Value "$BackgrPartsOnStep" -SourceName $taskName
        $content = Set-LuaAssignment -Content $content -Name "cloud_jitter_enabled" -Value "false" -SourceName $taskName -Optional
        $content = Set-LuaAssignment -Content $content -Name "backgr_jitter_enabled" -Value "false" -SourceName $taskName -Optional
        $content = Set-LuaAssignment -Content $content -Name "pstd_quick_test_steps" -Value "$CaseTimeSteps" -SourceName $taskName -Optional

        $content += @"

-- Verification benchmark harness limits. Original task file is unchanged.
pic_parameters.time_steps = math.min(pic_parameters.time_steps, $CaseTimeSteps)
pic_parameters.save_time_steps = 1
"@

        Set-Content -LiteralPath $targetMain -Value $content -Encoding UTF8
    }
}

$results = New-Object System.Collections.Generic.List[object]

foreach ($caseSpec in $allCases) {
    $sourceMain = Join-Path $RepoRoot $caseSpec.Main
    if (-not (Test-Path -LiteralPath $sourceMain)) {
        $results.Add([pscustomobject]@{
            Case = $caseSpec.Name
            Status = "missing"
            RunDir = ""
        })
        continue
    }

    $sourceDir = Split-Path -Parent (Resolve-Path -LiteralPath $sourceMain).Path
    $parentDir = Split-Path -Parent $sourceDir
    $runDir = Join-Path $parentDir ("VV_{0}_{1}" -f $caseSpec.Name, $Stamp)
    $logPath = Join-Path $runDir "openpic.log"

    $shortRun = ($caseSpec.Main -notmatch "04_VERIFICATION")
    $caseTimeSteps = $TimeSteps
    if ($caseSpec.PSObject.Properties.Name -contains "MaxTimeSteps") {
        $caseTimeSteps = [Math]::Min($caseTimeSteps, [int]$caseSpec.MaxTimeSteps)
    }
    Copy-TaskForRun -SourceMain $sourceMain -TargetDir $runDir -ShortRun $shortRun -CaseTimeSteps $caseTimeSteps

    Write-Host ""
    Write-Host "== $($caseSpec.Name) =="
    $exitCode = Invoke-OpenPicProcess -FilePath $OpenPic -Arguments @("main.lua") -WorkingDirectory $runDir -LogPath $logPath
    if ($exitCode -ne 0) {
        Write-Host "RUN FAIL exit=$exitCode"
        $results.Add([pscustomobject]@{
            Case = $caseSpec.Name
            Status = "run_fail"
            RunDir = $runDir
        })
        continue
    }

    # Production diagnostics archive and remove *.dat files after every save
    # step. The metric reader needs the whole-grid dump, so restore only that
    # compact verification input from the generated archives before measuring.
    $sevenZip = Join-Path $RepoRoot "7z.exe"
    if (Test-Path -LiteralPath $sevenZip) {
        Get-ChildItem -LiteralPath $runDir -Filter "*.zip" -File | ForEach-Object {
            & $sevenZip e -y ("-o{0}" -f $runDir) $_.FullName "all_xyz_grd_*.dat" | Out-Null
            if ($LASTEXITCODE -ne 0) {
                throw "Failed to extract whole-grid diagnostics from $($_.FullName)"
            }
        }
    }

    # In-process invocation: a nested powershell.exe returns pretty-printed
    # JSON as an array of lines, which ConvertFrom-Json cannot parse in 5.1.
    $measureArgs = @{
        RunRoot = $runDir
        Expectation = $caseSpec.Expectation
        AsJson = $true
    }
    if ($caseSpec.PSObject.Properties.Name -contains "DivBTolerance" -and $null -ne $caseSpec.DivBTolerance) {
        $measureArgs.DivBTolerance = $caseSpec.DivBTolerance
    }

    $metric = $null
    try {
        $metricJson = & $Measure @measureArgs
        $metric = (@($metricJson) -join "`n") | ConvertFrom-Json
    } catch {
        Write-Host "METRIC ERROR: $($_.Exception.Message)"
    }

    if ($null -ne $metric -and $metric.Ok) {
        # Expectation "None" runs verified nothing beyond exit code and a
        # parseable dump; label them so the summary is not read as physics.
        $status = if ($caseSpec.Expectation -eq "None") { "smoke_ok" } else { "pass" }
        Write-Host ("{0} rows={1} NP_mean={2:E3} UP_rms={3:E3} E_rms={4:E3} divB_Linf={5}" -f `
            $status.ToUpper(),
            $metric.Metrics.rows,
            $metric.Metrics.NP_mean,
            $metric.Metrics.UP_rms,
            $metric.Metrics.E_rms,
            $metric.Metrics.divB_Linf)
        $shownDir = $runDir
        if (-not $KeepArtifacts) {
            Remove-Item -LiteralPath $runDir -Recurse -Force
            $shownDir = "(removed)"
        }
        $results.Add([pscustomobject]@{
            Case = $caseSpec.Name
            Status = $status
            RunDir = $shownDir
        })
    } else {
        Write-Host "METRIC FAIL"
        if ($null -ne $metric) {
            @($metric.Failures) | ForEach-Object { Write-Host " - $_" }
        }
        $results.Add([pscustomobject]@{
            Case = $caseSpec.Name
            Status = "metric_fail"
            RunDir = $runDir
        })
    }
}

Write-Host ""
Write-Host "Summary:"
$results | Format-Table -AutoSize

$failed = @($results | Where-Object { $_.Status -notin @("pass", "smoke_ok") })
if ($failed.Count -gt 0) {
    exit 1
}

exit 0
