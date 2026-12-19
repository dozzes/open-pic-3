param(
    [string]$OpenPic = "",
    [string]$Stamp = (Get-Date -Format "yyyyMMdd_HHmmss"),
    [string[]]$Case,
    [switch]$KeepArtifacts
)

Set-StrictMode -Version Latest
$ErrorActionPreference = "Stop"

. (Join-Path $PSScriptRoot "lib\OpenPicTools.ps1")

$RepoRoot = (Resolve-Path -LiteralPath (Join-Path $PSScriptRoot "..")).Path
$Measure = Join-Path $RepoRoot "tools\Measure-GridMetrics.ps1"

if ([string]::IsNullOrWhiteSpace($OpenPic)) {
    # build\ first: tools\build_and_test builds open-pic there and only the
    # test suite in build-tests\, so an open-pic.exe in build-tests\ can be
    # older than the sources.
    $candidates = @(
        (Join-Path $RepoRoot "build\bin\Release\open-pic.exe"),
        (Join-Path $RepoRoot "build-tests\bin\Release\open-pic.exe")
    )
    $OpenPic = ($candidates | Where-Object { Test-Path -LiteralPath $_ } | Select-Object -First 1)
}

if ([string]::IsNullOrWhiteSpace($OpenPic) -or -not (Test-Path -LiteralPath $OpenPic)) {
    throw "open-pic.exe not found. Pass -OpenPic or build the project first."
}

# Seconds: the wall time of the case with its check, measured on 2026-12-19
# with the release build; only for the progress line, never a limit.
$allCases = @(
    [pscustomobject]@{
        Name = "uniform-equilibrium"
        Seconds = 2
        Main = "sim\tasks\04_VERIFICATION\UNIFORM_EQUILIBRIUM\main.lua"
        Expectation = "UniformEquilibrium"
    },
    [pscustomobject]@{
        Name = "uniform-equilibrium-ngp"
        Seconds = 2
        Main = "sim\tasks\04_VERIFICATION\UNIFORM_EQUILIBRIUM_NGP\main.lua"
        Expectation = "UniformEquilibrium"
    },
    [pscustomobject]@{
        Name = "uniform-equilibrium-tsc"
        Seconds = 2
        Main = "sim\tasks\04_VERIFICATION\UNIFORM_EQUILIBRIUM_TSC\main.lua"
        Expectation = "UniformEquilibrium"
    },
    [pscustomobject]@{
        Name = "linear-magnetosonic"
        Seconds = 130
        Main = "sim\tasks\04_VERIFICATION\LINEAR_MAGNETOSONIC\main.lua"
        Expectation = "None"
        PythonCheck = @("tools\make_verification_report.py", "{Root}", "--stamp", "{Stamp}", "--case", "{Case}")
    },
    [pscustomobject]@{
        Name = "linear-magnetosonic-pair2"
        Seconds = 190
        Main = "sim\tasks\04_VERIFICATION\LINEAR_MAGNETOSONIC_PAIR2\main.lua"
        Expectation = "None"
        PythonCheck = @("tools\make_verification_report.py", "{Root}", "--stamp", "{Stamp}", "--case", "{Case}")
    },
    # DivB tolerances are provisional until calibrated against reference runs.
    [pscustomobject]@{
        Name = "field-loop-divb"
        Seconds = 6
        Main = "sim\tasks\04_VERIFICATION\FIELD_LOOP_DIVB\main.lua"
        Expectation = "DivB"
        DivBTolerance = 1e-3
    },
    [pscustomobject]@{
        Name = "orszag-tang-2d"
        Seconds = 6
        Main = "sim\tasks\04_VERIFICATION\ORSZAG_TANG_2D\main.lua"
        Expectation = "DivB"
        DivBTolerance = 1e-3
    },
    [pscustomobject]@{
        Name = "inflow-density-conservation"
        Seconds = 70
        Main = "sim\tasks\04_VERIFICATION\INFLOW_DENSITY_CONSERVATION\main.lua"
        Expectation = "None"
        PythonCheck = @("tools\verify_inflow_density.py", "{RunDir}")
    },
    [pscustomobject]@{
        Name = "whistler-dispersion-coarse"
        Seconds = 35
        Main = "sim\tasks\04_VERIFICATION\WHISTLER_DISPERSION\COARSE\main.lua"
        Expectation = "None"
        PythonCheck = @("tools\make_verification_report.py", "{Root}", "--stamp", "{Stamp}", "--case", "{Case}")
    },
    [pscustomobject]@{
        Name = "whistler-dispersion-fine"
        Seconds = 50
        Main = "sim\tasks\04_VERIFICATION\WHISTLER_DISPERSION\FINE\main.lua"
        Expectation = "None"
        # Its convergence order is measured against COARSE of the same set,
        # so -Case must name both whistler cases.
        PythonCheck = @("tools\make_verification_report.py", "{Root}", "--stamp", "{Stamp}",
            "--case", "whistler-dispersion-coarse", "--case", "{Case}")
    }
)

# Expectation "None": Measure-GridMetrics checks only that the run left a
# parseable whole-grid dump. The physics of such a case is its PythonCheck:
# a script under tools\ run with these arguments ({RunDir}, {Root}, {Stamp}
# and {Case} are filled in), which must exit with 0. The report script takes
# its verdict from the case criterion in tools\make_verification_report.py,
# the same one the full report applies.
$VerificationRoot = Join-Path $RepoRoot "sim\tasks\04_VERIFICATION"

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
        [string]$TargetDir
    )

    # Every case here is a 04_VERIFICATION case, and each one already sets the
    # grid, particle count and duration its assertion needs. Copy them verbatim:
    # shortening a verification run invalidates exactly the physics it measures.
    New-Item -ItemType Directory -Force -Path $TargetDir | Out-Null
    $sourceDir = Split-Path -Parent $SourceMain
    Get-ChildItem -LiteralPath $sourceDir -File | ForEach-Object {
        Copy-Item -LiteralPath $_.FullName -Destination (Join-Path $TargetDir $_.Name) -Force
    }
}

$results = New-Object System.Collections.Generic.List[object]

$expectedTotal = ($allCases | Measure-Object -Property Seconds -Sum).Sum
Write-Host ("{0} cases, about {1:N1} min in all (run times of 2026-12-19):" -f $allCases.Count, ($expectedTotal / 60))
$allCases | ForEach-Object { Write-Host ("  {0,-30} ~{1} s" -f $_.Name, $_.Seconds) }
$setClock = [System.Diagnostics.Stopwatch]::StartNew()
$caseIndex = 0
$expectedDone = 0

foreach ($caseSpec in $allCases) {
    $caseIndex++
    $expectedLeft = $expectedTotal - $expectedDone
    $expectedDone += $caseSpec.Seconds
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

    Copy-TaskForRun -SourceMain $sourceMain -TargetDir $runDir

    Write-Host ""
    Write-Host ("== [{0}/{1}] {2} (~{3} s; set: {4:N1} min elapsed, ~{5:N1} min left) ==" -f `
        $caseIndex, $allCases.Count, $caseSpec.Name, $caseSpec.Seconds,
        $setClock.Elapsed.TotalMinutes, ($expectedLeft / 60))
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
    Expand-OpenPicGridDumps -RunDir $runDir -RepoRoot $RepoRoot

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

    $hasPythonCheck = $caseSpec.PSObject.Properties.Name -contains "PythonCheck"
    $checkOk = $true
    if ($null -ne $metric -and $metric.Ok -and $hasPythonCheck) {
        $python = Get-Command python -CommandType Application -ErrorAction SilentlyContinue | Select-Object -First 1
        $checkArgs = @($caseSpec.PythonCheck | ForEach-Object {
            $_.Replace("{RunDir}", $runDir).Replace("{Root}", $VerificationRoot).Replace("{Stamp}", $Stamp).Replace("{Case}", $caseSpec.Name)
        })
        $checkArgs[0] = Join-Path $RepoRoot $checkArgs[0]
        if ($null -eq $python) {
            Write-Host "CHECK ERROR: python not found on PATH; $($caseSpec.PythonCheck[0]) cannot run"
            $checkOk = $false
        } else {
            # Both scripts end with the measured value and the verdict.
            & $python.Source @checkArgs | Select-Object -Last 3 | ForEach-Object { Write-Host "  $_" }
            $checkOk = ($LASTEXITCODE -eq 0)
        }
    }

    if ($null -ne $metric -and $metric.Ok -and $checkOk) {
        # Expectation "None" runs without a PythonCheck verified nothing
        # beyond exit code and a parseable dump; label them so the summary
        # is not read as physics.
        $status = if ($caseSpec.Expectation -eq "None" -and -not $hasPythonCheck) { "smoke_ok" } else { "pass" }
        Write-Host ("{0} rows={1} NP_mean={2:E3} UP_rms={3:E3} E_rms={4:E3} divB_Linf={5}" -f `
            $status.ToUpper(),
            $metric.Metrics.rows,
            $metric.Metrics.NP_mean,
            $metric.Metrics.UP_rms,
            $metric.Metrics.E_rms,
            $metric.Metrics.divB_Linf)
        $results.Add([pscustomobject]@{
            Case = $caseSpec.Name
            Status = $status
            RunDir = $runDir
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

# Passed run directories go only now: the check of whistler-dispersion-fine
# reads the COARSE run of the same set.
if (-not $KeepArtifacts) {
    foreach ($result in $results) {
        if ($result.Status -in @("pass", "smoke_ok") -and $result.RunDir) {
            Remove-Item -LiteralPath $result.RunDir -Recurse -Force
            $result.RunDir = "(removed)"
        }
    }
}

Write-Host ""
Write-Host ("Summary ({0:N1} min):" -f $setClock.Elapsed.TotalMinutes)
$results | Format-Table -AutoSize

$failed = @($results | Where-Object { $_.Status -notin @("pass", "smoke_ok") })
if ($failed.Count -gt 0) {
    exit 1
}

exit 0
