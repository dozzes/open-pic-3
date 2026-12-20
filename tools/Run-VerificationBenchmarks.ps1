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

    # A case run by hand in its own directory leaves outputs there (out.log,
    # energy.txt, opic_config.txt); copied along, they would sit in the run
    # directory next to the new ones. In a git checkout only the files git
    # keeps are copied: tracked ones and new ones not yet added, never ignored
    # ones. Outside a checkout (a source archive) every file is copied.
    # git runs in the repository root with the case directory as a path
    # relative to it: started inside the case directory, it follows a
    # junction such as sim -> D:\... and finds no repository there.
    $git = Get-Command git -CommandType Application -ErrorAction SilentlyContinue | Select-Object -First 1
    $rootPrefix = $RepoRoot.TrimEnd('\') + '\'
    $names = $null
    if ($null -ne $git -and (Test-Path -LiteralPath (Join-Path $RepoRoot ".git")) -and
        [System.IO.Path]::GetFullPath($sourceDir).StartsWith($rootPrefix, [System.StringComparison]::OrdinalIgnoreCase)) {
        $relDir = [System.IO.Path]::GetFullPath($sourceDir).Substring($rootPrefix.Length).Replace('\', '/')
        $listed = @(& $git.Source -C $RepoRoot ls-files --cached --others --exclude-standard -- $relDir)
        if ($LASTEXITCODE -ne 0) {
            throw "git ls-files failed for $relDir (exit code $LASTEXITCODE)"
        }
        # Files of the case directory itself, not of its subdirectories.
        $names = @($listed | Where-Object { $_.StartsWith("$relDir/") } |
            ForEach-Object { $_.Substring($relDir.Length + 1) } | Where-Object { $_ -notmatch '/' })
    } else {
        $names = @(Get-ChildItem -LiteralPath $sourceDir -File | ForEach-Object { $_.Name })
    }
    foreach ($name in $names) {
        Copy-Item -LiteralPath (Join-Path $sourceDir $name) -Destination (Join-Path $TargetDir $name) -Force
    }
}

# One notation for every metric: .NET's "E3" writes 1.000E+000 and a bare
# double prints as 6.8350205E-16 or 0.
function Format-Metric {
    param($Value)
    return ([double]$Value).ToString("0.000e+00", [System.Globalization.CultureInfo]::InvariantCulture)
}

# The check scripts print for a terminal of their own. The report heads each
# case it builds with "== <case>" -- the FINE whistler check builds COARSE as
# well -- and ends with the path of its index page. Only the lines about this
# case are kept, at most the last three; the index path is returned apart and
# printed once, in the summary.
function Select-CheckLines {
    param(
        [string[]]$Lines,
        [string]$CaseName
    )

    $section = $CaseName
    $index = $null
    $kept = New-Object System.Collections.Generic.List[string]
    foreach ($line in $Lines) {
        if ($line -match '^== (.+)$') {
            $section = $Matches[1].Trim()
        } elseif ($line -match '^index: (.+)$') {
            $index = $Matches[1].Trim()
        } elseif ($section -eq $CaseName -and $line.Trim().Length -gt 0) {
            $kept.Add($line.Trim())
        }
    }
    return [pscustomobject]@{
        Lines = @($kept | Select-Object -Last 3)
        Index = $index
    }
}

# The scripts write UTF-8 (omega, Omega, plus-minus). PowerShell decodes a
# program's output with [Console]::OutputEncoding, by default the console's
# OEM code page, which turns those into mojibake, so it reads UTF-8 for the
# length of the call.
function Invoke-PythonScript {
    param(
        [string]$Python,
        [string[]]$Arguments
    )

    $savedEncoding = [Console]::OutputEncoding
    $savedPythonEncoding = $env:PYTHONIOENCODING
    try {
        [Console]::OutputEncoding = New-Object System.Text.UTF8Encoding $false
        $env:PYTHONIOENCODING = "utf-8"
        $output = @(& $Python @Arguments)
        $exitCode = $LASTEXITCODE
    } finally {
        [Console]::OutputEncoding = $savedEncoding
        $env:PYTHONIOENCODING = $savedPythonEncoding
    }
    return [pscustomobject]@{
        Output = $output
        ExitCode = $exitCode
    }
}

$python = Get-Command python -CommandType Application -ErrorAction SilentlyContinue | Select-Object -First 1
$reportScript = "tools\make_verification_report.py"
$results = New-Object System.Collections.Generic.List[object]
$reportIndex = $null
# Cases whose page the report has built through their check.
$reportedCases = [System.Collections.Generic.HashSet[string]]::new([System.StringComparer]::OrdinalIgnoreCase)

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
            Seconds = 0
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
    Write-Host ("[{0}/{1}] {2}  ~{3} s  (set: {4:N1} min elapsed, ~{5:N1} min left)" -f `
        $caseIndex, $allCases.Count, $caseSpec.Name, $caseSpec.Seconds,
        $setClock.Elapsed.TotalMinutes, ($expectedLeft / 60))
    $caseClock = [System.Diagnostics.Stopwatch]::StartNew()
    $exitCode = Invoke-OpenPicProcess -FilePath $OpenPic -Arguments @("main.lua") -WorkingDirectory $runDir -LogPath $logPath
    if ($exitCode -ne 0) {
        Write-Host "    RUN FAIL   exit code $exitCode; see $logPath.err"
        $results.Add([pscustomobject]@{
            Case = $caseSpec.Name
            Status = "run_fail"
            Seconds = [int]$caseClock.Elapsed.TotalSeconds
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
        Write-Host "    METRIC ERROR  $($_.Exception.Message)"
    }
    if ($null -ne $metric -and $metric.Ok) {
        Write-Host ("    grid   rows={0}  NP_mean={1}  UP_rms={2}  E_rms={3}  divB_Linf={4}" -f `
            $metric.Metrics.rows,
            (Format-Metric $metric.Metrics.NP_mean),
            (Format-Metric $metric.Metrics.UP_rms),
            (Format-Metric $metric.Metrics.E_rms),
            (Format-Metric $metric.Metrics.divB_Linf))
    }

    $hasPythonCheck = $caseSpec.PSObject.Properties.Name -contains "PythonCheck"
    $checkOk = $true
    if ($null -ne $metric -and $metric.Ok -and $hasPythonCheck) {
        $checkArgs = @($caseSpec.PythonCheck | ForEach-Object {
            $_.Replace("{RunDir}", $runDir).Replace("{Root}", $VerificationRoot).Replace("{Stamp}", $Stamp).Replace("{Case}", $caseSpec.Name)
        })
        $checkArgs[0] = Join-Path $RepoRoot $checkArgs[0]
        if ($null -eq $python) {
            Write-Host "    CHECK ERROR  python not found on PATH; $($caseSpec.PythonCheck[0]) cannot run"
            $checkOk = $false
        } else {
            $checkRun = Invoke-PythonScript -Python $python.Source -Arguments $checkArgs
            $checkOk = ($checkRun.ExitCode -eq 0)
            if ($caseSpec.PythonCheck[0] -eq $reportScript) {
                [void]$reportedCases.Add($caseSpec.Name)
            }
            $check = Select-CheckLines -Lines $checkRun.Output -CaseName $caseSpec.Name
            if ($check.Index) {
                $reportIndex = $check.Index
            }
            $label = "check"
            foreach ($line in $check.Lines) {
                Write-Host ("    {0,-6} {1}" -f $label, $line)
                $label = ""
            }
        }
    }

    if ($null -ne $metric -and $metric.Ok -and $checkOk) {
        # Expectation "None" runs without a PythonCheck verified nothing
        # beyond exit code and a parseable dump; label them so the summary
        # is not read as physics.
        $status = if ($caseSpec.Expectation -eq "None" -and -not $hasPythonCheck) { "smoke_ok" } else { "pass" }
    } elseif ($null -ne $metric -and $metric.Ok) {
        $status = "check_fail"
    } else {
        $status = "metric_fail"
        if ($null -ne $metric) {
            @($metric.Failures) | ForEach-Object { Write-Host "    - $_" }
        }
    }
    $seconds = [int]$caseClock.Elapsed.TotalSeconds
    Write-Host ("    {0,-6} {1} s" -f $status.ToUpper(), $seconds)
    $results.Add([pscustomobject]@{
        Case = $caseSpec.Name
        Status = $status
        Seconds = $seconds
        RunDir = $runDir
    })
}

# The checks above build the report one case at a time, only for the cases
# it judges. The pages of the other cases are built now, while their run
# directories still exist, so that the index lists every case of the set.
# The verdict stays the runner's; where the report reads a run otherwise,
# its lines are printed. The report reads only the run directories under
# 04_VERIFICATION.
$verificationPrefix = $VerificationRoot.TrimEnd('\') + '\'
$unreported = @($results | Where-Object {
        $_.RunDir -and $_.RunDir.StartsWith($verificationPrefix, [System.StringComparison]::OrdinalIgnoreCase) -and
        -not $reportedCases.Contains($_.Case)
    } | ForEach-Object { $_.Case })
if ($unreported.Count -gt 0 -and $null -ne $python) {
    $reportArgs = @((Join-Path $RepoRoot $reportScript), $VerificationRoot, "--stamp", $Stamp)
    foreach ($name in $unreported) {
        $reportArgs += @("--case", $name)
    }
    Write-Host ""
    Write-Host ("Report pages of the other {0} cases ..." -f $unreported.Count)
    $reportRun = Invoke-PythonScript -Python $python.Source -Arguments $reportArgs
    $section = ""
    $disagreements = New-Object System.Collections.Generic.List[string]
    foreach ($line in $reportRun.Output) {
        if ($line -match '^== (.+)$') {
            $section = $Matches[1].Trim()
        } elseif ($line -match '^index: (.+)$') {
            $reportIndex = $Matches[1].Trim()
        } elseif ($line.Trim() -match '^(FAIL|ERROR): ') {
            $disagreements.Add(("    report {0}: {1}" -f $section, $line.Trim()))
        }
    }
    if ($reportRun.ExitCode -ne 0 -and $disagreements.Count -eq 0) {
        $disagreements.Add("    report: exit code $($reportRun.ExitCode)")
        @($reportRun.Output | Select-Object -Last 3) | ForEach-Object { $disagreements.Add("    $_") }
    }
    $disagreements | ForEach-Object { Write-Host $_ }
}

# Passed run directories go only now: the check of whistler-dispersion-fine
# reads the COARSE run of the same set.
$removed = 0
if (-not $KeepArtifacts) {
    foreach ($result in $results) {
        if ($result.Status -in @("pass", "smoke_ok") -and $result.RunDir) {
            Remove-Item -LiteralPath $result.RunDir -Recurse -Force
            $result.RunDir = ""
            $removed++
        }
    }
}

Write-Host ""
Write-Host ("Summary ({0:N1} min):" -f $setClock.Elapsed.TotalMinutes)
$columns = @("Case", "Status", "Seconds")
if (@($results | Where-Object { $_.RunDir }).Count -gt 0) {
    $columns += "RunDir"
}
Write-Host (($results | Format-Table -Property $columns -AutoSize | Out-String -Width 4096).TrimEnd())
Write-Host ""
if ($removed -gt 0) {
    Write-Host "Run directories of the $removed passed cases removed; -KeepArtifacts keeps them."
}
if ($reportIndex) {
    Write-Host "Report: $reportIndex"
}

$failed = @($results | Where-Object { $_.Status -notin @("pass", "smoke_ok") })
if ($failed.Count -gt 0) {
    exit 1
}

exit 0
