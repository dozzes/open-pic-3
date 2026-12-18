# HYBRID_CONDITION_H_GT_CWPI

Two runs on either side of the condition

```text
h > c / omega_pi      (h > d_i, the ion inertial length)
```

which separates the coarse regime of a hybrid code, where the grid does
not resolve the Hall term, from the resolving regime. The condition, the
whistler-branch argument behind it and the time-step limit it sets are
derived in `docs/model/Hybrid_Condition_h_gt_cWpi.md`.

```text
VALID/main.lua      h / d_i = 1.389   (coarse side)
VIOLATED/main.lua   h / d_i = 0.439   (resolving side)
```

Both runs use the same grid, the same field and the same small transverse
Alfvenic perturbation. Only the background density differs, and with it
`d_i = c / omega_pi`.

## Parameters

Common:

```text
nodes       = 33
h           = 1 cm
B0          = 100 G (along z)
seed        = dBx = 1e-6 * B0 * sin(k z), dvx = 1e-6 * V_A * sin(k z),
              one wavelength across the box
time_steps  = 40, whole grid saved every 10 steps
```

VALID:

```text
n0       = 1e15 cm^-3
d_i      = 0.720 cm
h/d_i    = 1.389
```

VIOLATED:

```text
n0       = 1e14 cm^-3
d_i      = 2.277 cm
h/d_i    = 0.439
```

## Run

From the subcase directory, with `open-pic.exe` on the PATH or copied
there:

```bat
cd /d <repo>\sim\tasks\04_VERIFICATION\HYBRID_CONDITION_H_GT_CWPI\VALID
open-pic.exe main.lua
```

Both subcases are also part of `tools\Run-VerificationBenchmarks.ps1`
(`hybrid-condition-valid`, `hybrid-condition-violated`).

## What to Compare

- `h / d_i`: printed by `main.lua` at start-up. `h` is also recorded in
  `opic_config.txt`, and `d_i` is the `c_Wpi` column of the grid dumps
  (`diag/all_z_*_grd_*.dat` and the archived whole-grid
  `all_xyz_grd_<step>.dat`).
- `E`, `B` and `NP` from the same dumps.
- Growth or damping of short-wavelength structure between the two runs.

The benchmark runner checks only that both runs finish and produce the
dumps; it applies no physical acceptance criterion to this pair. The
comparison above is a demonstration of the condition, not a pass/fail
test.
