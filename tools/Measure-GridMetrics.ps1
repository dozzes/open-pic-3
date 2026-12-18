param(
    [Parameter(Mandatory = $true)]
    [string]$RunRoot,

    [string]$GridFile,

    [ValidateSet("None", "UniformEquilibrium", "DivB")]
    [string]$Expectation = "None",

    # Dump values are normalized by N_scale/B_scale, so 1.0 matches tasks
    # that set those scales equal to the initial NP/B (see verification_common.lua).
    [double]$NpExpected = 1.0,
    [double]$BExpected = 1.0,

    # Physical grid step. The x/y/z columns of the dump are node indices,
    # so divB needs this factor to be in physical units.
    [double]$GridStep = 1.0,

    [double]$NpMeanTolerance = 5e-2,
    [double]$NpRmsTolerance = 5e-2,
    [double]$UpRmsTolerance = 5e-2,
    [double]$ERmsTolerance = 5e-2,
    [double]$DivBTolerance = 5e-2,

    [switch]$AsJson
)

Set-StrictMode -Version Latest
$ErrorActionPreference = "Stop"

. (Join-Path $PSScriptRoot "lib\OpenPicTools.ps1")

function Get-LatestGridFile {
    param([string]$Root)

    $rootPath = (Resolve-Path -LiteralPath $Root).Path
    $all = @(Get-ChildItem -LiteralPath $rootPath -Recurse -File -Filter "*grd*.dat")

    # Prefer whole-grid dumps (SaveAllGrid filter -> all_xyz_grd_<step>.dat),
    # newest step first. The z-plane slices (all_z_<k>_grd_*.dat) match the
    # same glob and can win a LastWriteTime tie, silently measuring one plane.
    $whole = @($all | Where-Object { $_.Name -match '^all_xyz_grd_(\d+)\.dat$' } |
        Sort-Object { [int][regex]::Match($_.Name, '_grd_(\d+)\.dat$').Groups[1].Value })
    if ($whole.Count -gt 0) {
        return $whole[-1].FullName
    }

    $files = @($all | Where-Object { $_.Name -like "all*grd*.dat" } | Sort-Object LastWriteTime, FullName)
    if ($files.Count -eq 0) {
        $files = @($all | Sort-Object LastWriteTime, FullName)
    }
    if ($files.Count -eq 0) {
        throw "No *grd*.dat files found under $Root"
    }

    return $files[-1].FullName
}

function Get-ColumnStats {
    param(
        [object]$Table,
        [string]$Column,
        [double]$Expected = 0.0
    )

    if (-not $Table.Index.ContainsKey($Column)) {
        throw "Column not found: $Column"
    }

    $idx = $Table.Index[$Column]
    $sum = 0.0
    $sumSq = 0.0
    $errSq = 0.0
    $linf = 0.0
    $min = [double]::PositiveInfinity
    $max = [double]::NegativeInfinity

    foreach ($row in $Table.Rows) {
        $v = $row[$idx]
        $sum += $v
        $sumSq += $v * $v
        $err = $v - $Expected
        $errSq += $err * $err
        $linf = [Math]::Max($linf, [Math]::Abs($err))
        $min = [Math]::Min($min, $v)
        $max = [Math]::Max($max, $v)
    }

    $n = [Math]::Max($Table.Rows.Count, 1)
    return [pscustomobject]@{
        Mean = $sum / $n
        Rms = [Math]::Sqrt($sumSq / $n)
        ErrorRms = [Math]::Sqrt($errSq / $n)
        ErrorLinf = $linf
        Min = $min
        Max = $max
    }
}

function Get-VectorRms {
    param(
        [object]$Table,
        [string[]]$Columns
    )

    $sumSq = 0.0
    foreach ($row in $Table.Rows) {
        foreach ($column in $Columns) {
            $sumSq += $row[$Table.Index[$column]] * $row[$Table.Index[$column]]
        }
    }

    return [Math]::Sqrt($sumSq / [Math]::Max($Table.Rows.Count, 1))
}

function Get-DivBStats {
    param([object]$Table)

    foreach ($column in @("X", "Y", "Z", "Bx", "By", "Bz")) {
        if (-not $Table.Index.ContainsKey($column)) {
            return $null
        }
    }

    $xs = @($Table.Rows | ForEach-Object { $_[$Table.Index["X"]] } | Sort-Object -Unique)
    $ys = @($Table.Rows | ForEach-Object { $_[$Table.Index["Y"]] } | Sort-Object -Unique)
    $zs = @($Table.Rows | ForEach-Object { $_[$Table.Index["Z"]] } | Sort-Object -Unique)

    if ($xs.Count -lt 3 -or $ys.Count -lt 3 -or $zs.Count -lt 3) {
        return $null
    }

    # Coordinate columns hold node indices; scale spacings into physical units
    # or divB is wrong by 1/GridStep for any task with h != 1.
    $dx = ($xs[1] - $xs[0]) * $GridStep
    $dy = ($ys[1] - $ys[0]) * $GridStep
    $dz = ($zs[1] - $zs[0]) * $GridStep
    if ($dx -eq 0.0 -or $dy -eq 0.0 -or $dz -eq 0.0) {
        return $null
    }

    $grid = @{}
    foreach ($row in $Table.Rows) {
        $key = "{0:R}|{1:R}|{2:R}" -f $row[$Table.Index["X"]], $row[$Table.Index["Y"]], $row[$Table.Index["Z"]]
        $grid[$key] = $row
    }

    $sumAbs = 0.0
    $sumSq = 0.0
    $linf = 0.0
    $count = 0

    for ($ix = 1; $ix -lt $xs.Count - 1; ++$ix) {
    for ($iy = 1; $iy -lt $ys.Count - 1; ++$iy) {
    for ($iz = 1; $iz -lt $zs.Count - 1; ++$iz) {
        $xm = "{0:R}|{1:R}|{2:R}" -f $xs[$ix - 1], $ys[$iy], $zs[$iz]
        $xp = "{0:R}|{1:R}|{2:R}" -f $xs[$ix + 1], $ys[$iy], $zs[$iz]
        $ym = "{0:R}|{1:R}|{2:R}" -f $xs[$ix], $ys[$iy - 1], $zs[$iz]
        $yp = "{0:R}|{1:R}|{2:R}" -f $xs[$ix], $ys[$iy + 1], $zs[$iz]
        $zm = "{0:R}|{1:R}|{2:R}" -f $xs[$ix], $ys[$iy], $zs[$iz - 1]
        $zp = "{0:R}|{1:R}|{2:R}" -f $xs[$ix], $ys[$iy], $zs[$iz + 1]

        if (-not ($grid.ContainsKey($xm) -and $grid.ContainsKey($xp) -and
                  $grid.ContainsKey($ym) -and $grid.ContainsKey($yp) -and
                  $grid.ContainsKey($zm) -and $grid.ContainsKey($zp))) {
            continue
        }

        $divB = (($grid[$xp][$Table.Index["Bx"]] - $grid[$xm][$Table.Index["Bx"]]) / (2.0 * $dx)) +
                (($grid[$yp][$Table.Index["By"]] - $grid[$ym][$Table.Index["By"]]) / (2.0 * $dy)) +
                (($grid[$zp][$Table.Index["Bz"]] - $grid[$zm][$Table.Index["Bz"]]) / (2.0 * $dz))
        $abs = [Math]::Abs($divB)
        $sumAbs += $abs
        $sumSq += $divB * $divB
        $linf = [Math]::Max($linf, $abs)
        ++$count
    }}}

    if ($count -eq 0) {
        return $null
    }

    return [pscustomobject]@{
        L1 = $sumAbs / $count
        Rms = [Math]::Sqrt($sumSq / $count)
        Linf = $linf
        Count = $count
    }
}

$path = if ($GridFile) { (Resolve-Path -LiteralPath $GridFile).Path } else { Get-LatestGridFile -Root $RunRoot }
$table = Read-GridTable -Path $path

$np = Get-ColumnStats -Table $table -Column "NP" -Expected $NpExpected
$b = Get-ColumnStats -Table $table -Column "B" -Expected $BExpected
$eRms = Get-VectorRms -Table $table -Columns @("Ex", "Ey", "Ez")
$upRms = Get-VectorRms -Table $table -Columns @("UPx", "UPy", "UPz")
$divB = Get-DivBStats -Table $table

$metrics = [ordered]@{
    grid_file = $path
    rows = $table.Rows.Count
    NP_mean = $np.Mean
    NP_rms_error = $np.ErrorRms
    NP_linf_error = $np.ErrorLinf
    NP_min = $np.Min
    NP_max = $np.Max
    B_mean = $b.Mean
    B_rms_error = $b.ErrorRms
    UP_rms = $upRms
    E_rms = $eRms
    divB_L1 = if ($divB) { $divB.L1 } else { $null }
    divB_rms = if ($divB) { $divB.Rms } else { $null }
    divB_Linf = if ($divB) { $divB.Linf } else { $null }
}

$ok = $true
$failures = New-Object System.Collections.Generic.List[string]

# Every expectation, None included: a NaN passes each "-gt tolerance" test
# below, and a run whose fields went non-finite is not a smoke pass.
foreach ($name in @($metrics.Keys)) {
    $value = $metrics[$name]
    if ($value -is [double] -and ([double]::IsNaN($value) -or [double]::IsInfinity($value))) {
        $ok = $false
        $failures.Add("$name is not finite")
    }
}

if ($Expectation -eq "UniformEquilibrium") {
    if ([Math]::Abs($metrics.NP_mean - $NpExpected) -gt $NpMeanTolerance) {
        $ok = $false
        $failures.Add("NP_mean tolerance exceeded")
    }
    if ($metrics.NP_rms_error -gt $NpRmsTolerance) {
        $ok = $false
        $failures.Add("NP_rms_error tolerance exceeded")
    }
    if ($metrics.UP_rms -gt $UpRmsTolerance) {
        $ok = $false
        $failures.Add("UP_rms tolerance exceeded")
    }
    if ($metrics.E_rms -gt $ERmsTolerance) {
        $ok = $false
        $failures.Add("E_rms tolerance exceeded")
    }
}

# Both expectations require a computable divB; a silent skip here would let
# a z-plane-only dump pass a check the case exists to enforce.
if ($Expectation -in @("UniformEquilibrium", "DivB")) {
    if ($null -eq $metrics.divB_Linf) {
        $ok = $false
        $failures.Add("divB could not be computed (need a whole-grid dump with 3+ planes per axis)")
    }
    elseif ($metrics.divB_Linf -gt $DivBTolerance) {
        $ok = $false
        $failures.Add("divB_Linf tolerance exceeded")
    }
}

$result = [pscustomobject]@{
    Ok = $ok
    Expectation = $Expectation
    Metrics = [pscustomobject]$metrics
    Failures = @($failures)
}

if ($AsJson) {
    $result | ConvertTo-Json -Depth 6
} else {
    $result.Metrics | Format-List
    if ($ok) {
        Write-Host "PASS"
    } else {
        Write-Host "FAIL"
        $failures | ForEach-Object { Write-Host " - $_" }
    }
}

if (-not $ok) {
    exit 1
}
