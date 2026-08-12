# sim/lib — shared modules for `sim/tasks/04_VERIFICATION`

## Overview

This directory used to be the shared bundle for every `sim/tasks/*` case
(reached via `require("sim_core").run()`). That pipeline — `main.lua`
templates driving `sim_core.lua`/`state_compat.lua`/`init_particles.lua`/
`init_field.lua`/`applicability.lua`/`params_log.lua` — has been deleted: it
had no remaining real users. **The production case pipeline now lives in
`sim/lib/groups/`** (`state.groups[]`, role-based `"brake"`/`"background"`
physics) — see `sim/lib/groups/README.md` for creating new cases.

What remains here is a smaller set of modules with one real consumer in this
repository that bypasses `sim/lib/groups/` entirely:

- `sim/tasks/04_VERIFICATION/lib/verification_common.lua` — builds its own
  lattice box directly and injects perturbations via `field_fn`/
  `velocity_fn`/`density_fn`/`cylindrical_source(s)`/`extra_groups`. It sets
  the case-configuration globals itself (`backgr_dens`, `pi`, `c`, `e`, `me`,
  `mp`, `h`, `cloud_x/y/z_node`, `cloud_W0`, ...) that the modules below read.
  All 14 cases under `sim/tasks/04_VERIFICATION/` build on it.

The development repository has a second consumer of the same modules, the
`07_ZAKHAROV_COLLIMATED_FLOWS` family, which is why some of them are more
general than the verification suite alone would need.

Modules kept for this consumer:

```
sim/
|-- lib/                    This directory.
|   |-- README.md           This file.
|   |-- cgs.lua             Physical constants in CGS-Gaussian units.
|   |-- verification_physics.lua     Shared plasma-physics scale formulas (V_A, Wpi, Wci, ...).
|   |-- verification_callbacks.lua   Engine callback functions (boundary conditions, diagnostics).
|   |-- verification_diag.lua        Per-step energy logging and .dat file archiving.
|   |-- verification_bound_cond.lua  Boundary condition implementations (staggered C-grid aware).
|   |-- em_field.lua        EM field initialization utilities (uniform, dipole, ...).
|   |-- parts_count.lua     Particle count estimation (cloud sphere, background box).
|   |-- print_mpi.lua       MPI-aware console output (prints only from rank 0).
|   |-- utils.lua           Portable OS utilities (mkdir, copy, remove, clear screen).
|
|-- lib/groups/             Production case pipeline. See its own README.md.
|
|-- tasks/                  One subdirectory per simulation case.
```

None of these modules read or write case-configuration globals themselves
except by convention with `verification_common.lua` — there is no
`sim_core.lua` orchestrator left in this directory to call them in a fixed
order; `verification_common.lua` calls what it needs directly.

---

## Module Reference

### cgs.lua

Hands the engine's physical constants to Lua as a plain table, in CGS-Gaussian
units.

**Why the numbers are not written in this file.** They used to be, and they did
not agree with the engine's: `c` was `2.9979e10` here against `2.99792458e10` in
`src/config/constants.h`. A case that sets up an exact motional field
`E = (v/c) x B` from these constants then handed the solver a field that
disagreed with the one the solver itself computes, uniformly over the whole box
and in the sixth digit — visible in any run with no dissipation, where the field
is supposed to come out exact. `cgs.lua` now reads `PIC.Constants`, published by
`bind_to_lua.cpp` before the case script runs, and raises an error if it is
absent; there is one set of physical constants in this code and it is the
engine's.

**Why CGS-Gaussian?**
Plasma physics historically uses CGS-Gaussian because Maxwell's equations take
a symmetric form and the speed of light `c` appears explicitly in the field
coupling, making electromagnetic normalization transparent.  The relation
`E [statV/cm]`, `B [Gauss]`, `n [cm^-3]` is self-consistent without
conversion factors.

| Symbol | Value | Units | Meaning |
|--------|-------|-------|---------|
| `c`    | 2.99792458e+10 | cm/s | Speed of light |
| `e`    | 4.80320427e-10 | esu  | Elementary charge |
| `me`   | 9.10938356e-28 | g    | Electron mass |
| `mp`   | 1.6726219e-24  | g    | Proton mass |

The values above are `src/config/constants.h`, quoted here for reading only —
change them there.

---

### verification_physics.lua

**Role:** Shared scale formulas (`alfven_speed`, `ion_plasma_frequency`,
`ion_cyclotron_frequency`, `cloud_ions_num_from_Ma_Delta`) used identically by
`verification_common.lua`'s own derivation and by the collimated-flow cases in
the development repository, so verification checks the same definitions used
elsewhere.

| Function | Formula | Physical meaning |
|----------|---------|-----------------|
| `alfven_speed(B, dens, mi)` | `B / sqrt(4*pi*n*m)` | Alfven speed — speed of low-frequency EM waves |
| `ion_plasma_frequency(Z, dens, mi)` | `Z*e * 2*sqrt(pi*n/m)` | Ion plasma frequency |
| `ion_cyclotron_frequency(Z, B, mi)` | `Z*e*B / (m*c)` | Ion cyclotron frequency |
| `cloud_ions_num_from_Ma_Delta(Ma, Delta, p)` | inverts `Rg = Rb/Ma^(2/3)`, `Delta = (Rg/RL)^2` | picks `cloud_ions_num` from a target (Ma, Delta) instead of iterating by hand |

---

### verification_callbacks.lua

**Role:** Defines the global functions the C++ engine calls during the
simulation loop, for cases built on `verification_common.lua`.

**Callback execution order per time step:**

```
on_iteration_begin()           -- inject inflow particles (if background flows)
  |
  +-- [engine] update B (half step, Faraday)
  +-- [engine] compute UE from curl(B)
  +-- [engine] compute E from Ohm's law
  +-- [engine] push particles (Boris)
  |
on_particles_moved_half_time()
  |
  +-- [engine] scatter density and momentum to grid
  |
on_set_boundary_NP()           -- fix ion density at domain walls
on_set_boundary_group_NP()     -- per-group variant
on_set_boundary_UP()           -- fix ion bulk velocity
on_set_boundary_group_UP()     -- per-group variant
on_set_boundary_UE()           -- fix electron velocity
on_set_boundary_Te()           -- fix electron temperature
on_set_boundary_eta()          -- fix resistivity
on_set_boundary_EF()           -- fix electric field
on_set_boundary_MF()           -- fix magnetic field
  |
  +-- [engine] update B (second half step, corrector)
  +-- [engine] move particles to full step
  |
on_particles_moved_full_time()
on_iteration_end()             -- energy diagnostics, file archiving
```

**Background inflow:**
For a flowing background (`backgr_flow_Ma_x != 0`), particles stream out of
the downstream boundary.  `on_iteration_begin()` injects new particle planes
at the inflow boundary to maintain a steady-state density.  The injection rate
is controlled by accumulating `vx * tau` each step and adding one plane per
`backgr_part_dist` of accumulated displacement.

---

### verification_diag.lua

**Role:** Per-step energy diagnostics and output file management.

**Energy log (energy.txt):**

Each row corresponds to one save step and contains:

| Column | Formula | Physical meaning |
|--------|---------|-----------------|
| `t` | `step * tau / T_scale` | Normalized time (in units of 1/Wci) |
| `W_cloud` | (reserved) | Cloud ion kinetic energy / W0 |
| `W_backgr` | (reserved) | Background ion kinetic energy / W0 |
| `W_mf` | `sum(B^2) / (8*pi) / W0` | Magnetic field energy / W0 |
| `W_e` | `sum(n*me*Ue^2/2) / W0` | Electron kinetic energy / W0 |

`W0 = 0.3 * M_cloud * V_max^2` is the initial cloud kinetic energy used as
the normalization reference; `pi`, `c`, `e`, `me`, `mp`, `h`, `cloud_W0`, and
the `cloud_*_node` plane indices are globals set by
`verification_common.lua`, not by anything in this directory.

**File archiving:**
The engine writes one `.dat` file per saved field quantity per time step.  A
long run produces thousands of files.  At each save step, `verification_diag.lua`
copies the relevant cross-section planes into `diag/`, then packs all `.dat` files
into a timestep-named `.zip` archive and removes the originals, keeping the
working directory clean.

---

### verification_bound_cond.lua

**Role:** Implements boundary condition updates for the staggered C-grid.

Provides `nonperturbed_*` functions that copy interior values into boundary
ghost cells, making the wall look like an undisturbed plasma (transparent /
open boundary).  The `nonperturbed_flow_*` variants additionally force boundary
cells to the background drift value to sustain a stationary inflow condition,
reading `backgr_dens`/`backgr_vx/vy/vz`/`backgr_flow_boundary_cells_x/yz` —
globals set by `verification_common.lua`.

All functions are staggering-aware: face-centered components (`E`, `UP`, `UE`,
`B`) use a different extrapolation offset than cell-centered scalars (`NP`,
`Te`, `eta`).

---

### em_field.lua

**Role:** Utility library for initializing electromagnetic fields on the grid.

| Function | Description |
|----------|-------------|
| `uniform(grid, Ex,Ey,Ez,Bx,By,Bz)` | Set uniform E and B everywhere |
| `dipole_equator(grid, B0, ratio)` | Set a magnetic dipole field along the equator |

---

### parts_count.lua

**Role:** Pre-counts macro-particles before allocating the particle array,
for the cloud-sphere-plus-background-lattice geometry `verification_common.lua`
uses.

| Function | Returns |
|----------|---------|
| `get_cloud_parts_num(R0, dist)` | Number of cloud macro-particles in the 8-octant sphere |
| `get_backgr_parts_num(...)` | Number of background macro-particles in the box minus sphere |

`sim/lib/groups/init_particles.lua` owns the equivalent counting logic for
the `groups/` pipeline instead of reusing this module — see that file's
header for why.

---

### print_mpi.lua

**Role:** MPI-safe console output.

In a multi-process run each rank would otherwise print identical messages,
flooding the terminal.  `print_mpi.print_root(proc_idx, ...)` prints only when
`proc_idx == 0` (the master rank).

---

### utils.lua

**Role:** Portable OS utilities that work on both Windows and Linux/macOS.

| Symbol | Windows | Linux/macOS |
|--------|---------|-------------|
| `utils.CP` | `copy /y` | `cp` |
| `utils.RM` | `del /q` | `rm -f` |
| `utils.MOVE` | `move` | `mv` |
| `utils.DEVNULL` | `> nul 2>&1` | `> /dev/null 2>&1` |
| `utils.clear_cmd()` | `cls` | `clear` |
| `utils.ensure_dir(d)` | `if not exist d mkdir d` | `mkdir -p d` |
| `utils.copy_pattern(p,d)` | `copy /y p d` | `cp p d` |
| `utils.remove_pattern(p)` | `del /q p` | `rm -f p` |

`copy_pattern` and `remove_pattern` append `utils.DEVNULL`: a diagnostic step
asks for patterns that may legitimately match nothing, and the shell announces
that as `Could Not Find ...` on stdout.  The exit status is still returned.

---

## Physics Background

### Hybrid PIC model

The code uses a **hybrid kinetic-fluid** model:

- **Ions** are kinetic: each macro-particle is pushed by the full Lorentz force
  using the Boris algorithm (time-reversible, energy-conserving).
- **Electrons** are a massless fluid: their velocity is determined
  instantaneously from `curl(B) = (4*pi/c)*J` (Ampere's law without
  displacement current, valid for `omega << Wpe`).

The field equations are:

```
Faraday:   dB/dt = -c * curl(E)
Ohm:       E = (UE x B)/c - grad(Pe)/(n*e) + eta*J
Pe = n*k_B*Te   (electron pressure, adiabatic or isothermal)
```

Ions provide `n` and `J_i` via scatter; electrons close the system.

### Time integration (leapfrog)

Fields and particles are staggered in time:

```
t:       B^(n-1/2) ... B^(n+1/2) ... B^(n+1) ...
         E^n              E^(n+1)
         r^n                 r^(n+1)
         v^(n-1/2)              v^(n+1/2)
```

The half-step stagger means the Boris push is second-order accurate in time
without requiring a corrector.

### Electron closure parameters (eta, chi, kappa)

The electron fluid is closed by three tunable coefficients, set via
`state.resistivity`/`state.electron_thermal_conductivity_override`/
`state.kappa_friction`/`state.kappa_B_ref` in the `groups/` pipeline (see
`sim/lib/groups/sim_core.lua`), or as globals for cases built on
`verification_common.lua`.
Textbook-style guide with full derivations (`Eta_Chi_Kappa_Guide.md`) and the
detailed measurements behind every claim here (`M20D14_Analysis_Notes.md`,
2026-07-08 reference entry) live in the development repository. Example numbers
below are for the MA20/D14 article grid (h = 1.46 cm, tau = 1.04e-8 s,
n0 = 1e15 cm^-3, B0 = 100 G, Te_ref = 1 eV).

| Parameter | Units | Acts on | Measured effect on the m=4 grid mode |
|-----------|-------|---------|--------------------------------------|
| `resistivity` (+ Spitzer knobs) | s | B (diffusion), Te (Joule) | dominant: adaptive eta(Te) -> Q4 ~ 0.018, const eta -> ~0.010 |
| `electron_thermal_conductivity` | cm^2/s | Te only | none, under any eta model |
| `kappa_friction` + `kappa_B_ref` | dimensionless / G | B, Te, ion velocities | strongly AMPLIFIES at kappa=0.1: peak Q4 2x CHI0, 5x ETACONST (measured) |

**eta — resistivity [s].**
Electron-ion collisions. Computed physically (Spitzer at `Te_ref` = 1 eV);
do not set by hand. Enters Ohm's law as `eta*(c/4pi)*curl(B)`
and Joule heating `dTe = eta*j^2*tau/(1.5*n*k_B)`. In the induction equation
it acts as magnetic diffusion with per-step diffusion number
`D = eta*c^2*tau/(4*pi*h^2)` (~0.04 at base_eta) — the grid-scale (2h)
checkerboard in B is damped by `|1 - 12*D|` ~ 0.52 per step, making eta the
main damper of grid-scale field noise. The explicit term requires D <= 1/6;
the engine caps eta at `eta_stab` (D = 0.1) automatically. The adaptive
scaling `eta = base_eta*(Te_ref/Te)^1.5` weakens damping at the hot
compressed front (Te > Te_ref -> eta down to 0.5-0.8x base_eta) exactly
where the m=4 mode grows — the measured driver of the mode. Knobs:

- `Spitzer_eta_floor_mult = 1.0` — floor eta at base_eta; structurally binds
  only where Te > Te_ref (the front), leaves the cold cavity's adaptive
  behavior untouched. Minimal-footprint fix; suppresses the m=4 distortion
  x1.95-2.7 across all fields (NP, B, E, UP, UE).
- `Spitzer_Te_ref = 0` — constant eta everywhere (diagnostic switch).
  WARNING: the grid dump normalizes its Te column by this value, so Te
  becomes `inf` in the dump (artifact, not physics).
- `Spitzer_Te_smooth_passes` — binomial smoothing of the Te fed to eta;
  measured to have no effect (the front eta deficit is a smooth trend over
  tens of cells, not single-cell noise).
- `hyper_resistivity` (eta4 [s*cm^2]) — separate k^4 induction filter
  outside Ohm's law; selectively damps 2h modes, particles never feel it.

**chi — electron heat conduction [cm^2/s].**
`electron_thermal_conductivity`; physical Spitzer value for this regime is
`chi_e = 3.2*v_Te^2*tau_e = 1.93e5` (Te = 1 eV, n = 1e15, NRL formulary).
Solved by an implicit ADI/Thomas solver (`src/heat_solver.h`) —
unconditionally stable at any value; `<= 0` disables it entirely.
IMPLEMENTATION NOTE: the effective diffusivity is
`chi * clamp(Te/(eta + 1e-12), 1e-6, 100)`; at typical scales Te/eta ~ 1e17,
so the clamp is ALWAYS saturated — the solver effectively runs with a
uniform `100*chi`, and the advertised Spitzer-like Te^2.5 modulation never
engages. Measured repeatedly (CHI1E3, CHI_SPITZER, ETACONST_CHISPITZER):
no effect on the m=4 mode — the mode lives in B/currents, chi only diffuses
Te, and the Te->eta(Te) path is a smooth large-scale trend that per-step
diffusion (~0.09 h^2/tau even with the x100) barely changes.

**kappa — legacy-code-style interspecies friction (dimensionless).**
`kappa_friction` (analog of the legacy code's `xappa`) with `kappa_B_ref`
(analog of its field unit h0, i.e. Bz0). When both > 0 this REPLACES the
Spitzer eta model with the legacy two-fluid friction closure — three
channels as one package:

1. Ohm's law: per-cell `eta = kappa*B_ref/(c*e*ne)` — no Te feedback,
   proportional to 1/ne (weak in the dense shell, strong in rarefaction,
   capped at `eta_stab` where 1/ne diverges toward the cavity).
2. Friction heating: the same eta feeds the Joule term (equals the legacy
   `0.5*tau*xappa*|Ui-Ue|^2`).
3. Ion drag: every ion feels `du/dt = kappa*Omega_ci*(Ue - u)`, applied as
   an exact implicit sub-step after the Boris push (unconditionally stable).
   This is the ion-side half of the friction that standard hybrid schemes
   drop; it damps currents (including grid-scale current noise) directly in
   velocity space.

Conversions: `eta_equiv(n) = kappa*B_ref/(c*e*n)`;
`kappa_equiv(eta) = eta*c*e*n/B_ref`. For this regime: legacy `kappa = 0.1`
corresponds to `eta = 6.94e-16 s` at n0 (~165x weaker than Spitzer
base_eta); conversely our base_eta corresponds to `kappa ~ 16.5`
(physically `nu = kappa*Omega_ci ~ (m_e/m_i)*nu_ei`). Measured impact on
the m=4 mode (MA20_D14_UNIF_TE_KAPPA01, 2026-07-08): the damping deficit
dominates — peak Q4 = 0.061, 2x worse than CHI0 and 5x worse than
ETACONST; neither removing the Te feedback nor the ion drag at
0.1*Omega_ci compensates the ~165x weaker B-noise damping. Treat the
kappa mode as a legacy-comparison control point, not a production
setting. Keep `Spitzer_Te_ref` nonzero: the kappa branch ignores it for
eta, but the Te dump column is still normalized by it.

### Grid staggering (Yee C-grid)

```
Cell (i,j,k):

  B components (edges):
    Bx at (i+1/2, j,     k    )
    By at (i,     j+1/2, k    )
    Bz at (i,     j,     k+1/2)

  E components (faces):
    Ex at (i,     j+1/2, k+1/2)
    Ey at (i+1/2, j,     k+1/2)
    Ez at (i+1/2, j+1/2, k    )

  Scalars (cell center):
    NP, Te, eta at (i+1/2, j+1/2, k+1/2)
```

The staggering ensures that the discrete curl operators satisfy
`div(curl(E)) = 0` exactly, preventing spurious charge accumulation.
