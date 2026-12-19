# Shared helpers for OpenPIC PowerShell tooling.
# Dot-source from a sibling script:  . (Join-Path $PSScriptRoot "lib\OpenPicTools.ps1")

# Parses a tab-separated *grd*.dat dump written by src/save_grid.cpp.
# Returns Path, Header (string[]), Index (column name -> position, case-insensitive),
# and Rows (List[double[]]).
function Read-GridTable {
    param([string]$Path)

    # ReadAllLines instead of Get-Content: whole-grid dumps are ~36k lines and
    # per-object pipeline dispatch dominates the runtime in PowerShell 5.1.
    $allLines = [System.IO.File]::ReadAllLines($Path)
    $lines = [System.Collections.Generic.List[string]]::new()
    foreach ($line in $allLines) {
        if ($line.Trim().Length -gt 0) { $lines.Add($line) }
    }
    if ($lines.Count -eq 0) {
        throw "${Path}: empty file"
    }

    $header = $lines[0].Trim() -split "\s+"
    $index = @{}
    for ($i = 0; $i -lt $header.Count; ++$i) {
        $index[$header[$i]] = $i
    }

    $invariant = [System.Globalization.CultureInfo]::InvariantCulture
    # The C++ stream writes a non-finite value as inf, -inf or nan (MSVC also
    # as -nan(ind)), which [double]::Parse in .NET Framework rejects. A column
    # can hold one legitimately -- Ma is inf wherever B = 0 -- so the token is
    # read as the value it names; Measure-GridMetrics fails a run whose
    # checked metrics come out non-finite.
    $nonFinite = @{
        "inf" = [double]::PositiveInfinity
        "+inf" = [double]::PositiveInfinity
        "-inf" = [double]::NegativeInfinity
        "nan" = [double]::NaN
        "-nan" = [double]::NaN
        "nan(ind)" = [double]::NaN
        "-nan(ind)" = [double]::NaN
    }
    $rows = New-Object System.Collections.Generic.List[double[]]
    for ($lineIndex = 1; $lineIndex -lt $lines.Count; ++$lineIndex) {
        $fields = $lines[$lineIndex].Trim() -split "\s+"
        if ($fields.Count -ne $header.Count) {
            $lineNo = $lineIndex + 1
            throw "${Path}:${lineNo}: expected $($header.Count) columns, got $($fields.Count)"
        }

        $values = New-Object double[] $fields.Count
        for ($i = 0; $i -lt $fields.Count; ++$i) {
            $token = $fields[$i].ToLowerInvariant()
            $values[$i] = if ($nonFinite.ContainsKey($token)) { $nonFinite[$token] } else { [double]::Parse($fields[$i], $invariant) }
        }
        $rows.Add($values)
    }

    return [pscustomobject]@{
        Path = $Path
        Header = $header
        Index = $index
        Rows = $rows
    }
}

# Runs an executable to completion with stdout/stderr redirected to $LogPath
# and "$LogPath.err". Returns the process exit code.
function Invoke-OpenPicProcess {
    param(
        [string]$FilePath,
        [string[]]$Arguments,
        [string]$WorkingDirectory,
        [string]$LogPath
    )

    # stdin is an empty file. Otherwise -WindowStyle Hidden gives the process
    # a console of its own, which open-pic takes for an interactive one: after
    # a Lua error it then waits for a key in a window nobody sees, and the
    # caller hangs instead of getting the exit code.
    $emptyInput = [System.IO.Path]::GetTempFileName()
    try {
        $process = Start-Process -FilePath $FilePath `
            -ArgumentList $Arguments `
            -WorkingDirectory $WorkingDirectory `
            -RedirectStandardInput $emptyInput `
            -RedirectStandardOutput $LogPath `
            -RedirectStandardError "$LogPath.err" `
            -Wait `
            -PassThru `
            -WindowStyle Hidden
        return $process.ExitCode
    }
    finally {
        Remove-Item -LiteralPath $emptyInput -ErrorAction SilentlyContinue
    }
}

# Restores the whole-grid dumps a run archived away, so that Measure-GridMetrics
# has a volume to measure instead of the z-plane slices that survive unpacked.
#
# Which archive a run leaves behind changed on 2026-08-20: the diagnostics were
# packed with "7z a -tzip -mx1" into <step>.zip before that date and with
# "7z a -t7z -mx3" after it. A caller that names one of the two forms stops
# finding anything the day the writer changes -- the verification benchmark then
# measured the one z-plane left on disk, could not form a divergence from a
# single plane, and reported a failure that had nothing to do with the physics
# it was checking. Both forms are accepted here, and a case directory may hold
# them side by side.
function Expand-OpenPicGridDumps {
    param(
        [Parameter(Mandatory = $true)][string]$RunDir,
        [Parameter(Mandatory = $true)][string]$RepoRoot
    )

    # A run made without 7-Zip leaves its whole-grid dumps unpacked in place,
    # where Measure-GridMetrics reads them; there is nothing to restore.
    $archives = @(Get-ChildItem -LiteralPath $RunDir -File |
        Where-Object { $_.Extension -in @(".7z", ".zip") })
    if ($archives.Count -eq 0) {
        return
    }

    # A 7z.exe next to the repository first, then the one on PATH: the Lua
    # diagnostics pack the archives with a bare "7z", so a run that produced
    # them had one there. 7z.exe is git-ignored, so a fresh clone has none in
    # its root; returning quietly then left only the z-plane slices to measure
    # and every divB check failed for want of a volume.
    $sevenZip = Join-Path $RepoRoot "7z.exe"
    if (-not (Test-Path -LiteralPath $sevenZip)) {
        $onPath = Get-Command 7z -CommandType Application -ErrorAction SilentlyContinue | Select-Object -First 1
        if ($null -eq $onPath) {
            throw "7z.exe not found in $RepoRoot or on PATH; cannot restore the whole-grid dumps of $RunDir"
        }
        $sevenZip = $onPath.Source
    }

    # Measure-GridMetrics reads only the whole-grid dump of the latest step,
    # so restore that one: the archives are named <step>.7z, newest first.
    # Restoring every dump wrote ~240 MB into a magnetosonic run directory for
    # nothing. An archive without a whole-grid dump is skipped for the next.
    $ordered = @($archives | Sort-Object -Descending `
        @{ Expression = { if ($_.BaseName -match '^\d+$') { [int]$_.BaseName } else { -1 } } },
        LastWriteTime)
    foreach ($archive in $ordered) {
        & $sevenZip e -y ("-o{0}" -f $RunDir) $archive.FullName "all_xyz_grd_*.dat" | Out-Null
        if ($LASTEXITCODE -ne 0) {
            throw "Failed to extract whole-grid diagnostics from $($archive.FullName)"
        }
        if (@(Get-ChildItem -LiteralPath $RunDir -File -Filter "all_xyz_grd_*.dat").Count -gt 0) {
            return
        }
    }
}
