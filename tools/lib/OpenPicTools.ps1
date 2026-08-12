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
    $rows = New-Object System.Collections.Generic.List[double[]]
    for ($lineIndex = 1; $lineIndex -lt $lines.Count; ++$lineIndex) {
        $fields = $lines[$lineIndex].Trim() -split "\s+"
        if ($fields.Count -ne $header.Count) {
            $lineNo = $lineIndex + 1
            throw "${Path}:${lineNo}: expected $($header.Count) columns, got $($fields.Count)"
        }

        $values = New-Object double[] $fields.Count
        for ($i = 0; $i -lt $fields.Count; ++$i) {
            $values[$i] = [double]::Parse($fields[$i], $invariant)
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

    $process = Start-Process -FilePath $FilePath `
        -ArgumentList $Arguments `
        -WorkingDirectory $WorkingDirectory `
        -RedirectStandardOutput $LogPath `
        -RedirectStandardError "$LogPath.err" `
        -Wait `
        -PassThru `
        -WindowStyle Hidden

    return $process.ExitCode
}

# Replaces the right-hand side of a top-level "name = ..." Lua assignment.
# Warns instead of silently no-opping when the variable is absent: a renamed
# task variable must not leave a full-length production value in effect.
# -Optional suppresses the warning for variables not every task defines.
function Set-LuaAssignment {
    param(
        [string]$Content,
        [string]$Name,
        [string]$Value,
        [string]$SourceName,
        [switch]$Optional
    )

    # Escaped so dotted groups-schema names ("state.braking_times") match
    # literally instead of letting the dot stand for any character.
    $pattern = "(?m)^(\s*" + [regex]::Escape($Name) + "\s*=\s*).+$"
    if ($Content -notmatch $pattern) {
        if (-not $Optional) {
            Write-Warning "${SourceName}: no line matched '$Name = ...'; original value left in effect"
        }
        return $Content
    }
    return $Content -replace $pattern, "`${1}$Value"
}
