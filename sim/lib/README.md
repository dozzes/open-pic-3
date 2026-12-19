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
| `c`    | 2.99792458e+10 | cm/s | Speed of light (exact) |
| `e`    | 4.803204713e-10 | esu | Elementary charge (exact) |
| `me`   | 9.1093837139e-28 | g  | Electron mass (CODATA 2022) |
| `mp`   | 1.67262192595e-24 | g | Proton mass (CODATA 2022) |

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
  +-- [engine] move particles half a step on their velocities, to the push
on_particles_moved_full_time() -- the name predates the move's place here
  |
  +-- [engine] advance B by half a step, in field_substeps pieces; every piece
  |            sweeps the boundaries itself: on_set_boundary_MF (predictor),
  |            on_set_boundary_UE, on_set_boundary_EF (field of the middle),
  |            on_set_boundary_MF again (corrector)
  +-- [engine] compute UE from curl(B)
on_set_boundary_UE()           -- fix electron velocity
  +-- [engine] resistivity, then electron thermodynamics
on_set_boundary_eta()          -- fix resistivity
  +-- [engine] electron heat conduction
on_set_boundary_Te()           -- fix electron temperature
  +-- [engine] resistivity again, for the field the particles will be pushed by
on_set_boundary_eta()
  +-- [engine] compute E from Ohm's law
on_set_boundary_EF()           -- fix electric field
  |
  +-- [engine] trial pass: push copies of the particles, weigh them, sum,
  |            smooth on filter steps, average with the previous step's deposit
on_set_boundary_UP()           -- the field the particles are pushed by is
on_set_boundary_NP()           --   built from this average: the same hooks
on_set_boundary_eta()          --   as below, then resistivity, UE and E again
on_set_boundary_UE()
on_set_boundary_EF()
  |
  +-- [engine] push particles (Boris) AND weigh them onto the grid -- one pass
  +-- [engine] sum the thread buffers (and, under MPI, the ranks)
  +-- [engine] smooth the sources, on filter steps
  +-- [engine] ion bulk velocity from the accumulated moments
on_set_boundary_UP()           -- fix ion bulk velocity
  +-- [engine] normalize the density
on_set_boundary_NP()           -- fix ion density, before the floor is applied
  +-- [engine] apply the density floor, then close the electron energy books
on_set_boundary_Te()           -- second time this step
  |
  +-- [engine] per-group diagnostic grids -- ON SAVE STEPS ONLY
on_set_boundary_group_UP()     -- per-group variant, save steps only
on_set_boundary_group_NP()     -- per-group variant, save steps only
  |
  +-- [engine] E, UE and eta back as the first E found them; advance B the
  |            other half, same pieces, then hyper-resistivity
  |
on_iteration_end()             -- energy diagnostics, file archiving
```

There is no hook between the push and the weighing, because there is no point
where one could be honoured: they are a single pass over the particles, so a
hook between them would be able to change a particle whose charge and momentum
are already in the density the fields are then solved from.  Work that has to
happen before the particles are weighed goes in `on_iteration_begin` or
`on_particles_moved_full_time`; both run before the trial pass.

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
| `W_mf` | `h^3 * sum(B^2) / (8*pi) / W0` | Magnetic field energy / W0 |
| `W_e` | `h^3 * sum(n*me*Ue^2/2) / W0` | Diagnostic electron kinetic energy / W0 |
| `W_the` | `h^3 * sum(1.5*n*k_B*Te) / W0` | Electron thermal energy / W0 |

Particle kinetic energies are measured by the native pusher and saved in
`energy_kin.txt` in erg. `verification_diag.lua` writes no placeholder
`W_cloud` or `W_backgr` columns. Its fields are evaluated at the full step.
The particle velocities stand there too in runs with the time-centred ion
push field, and half a step earlier in older runs; `opic_config.txt` names
the level (`frame particle time`). Even at one time level, a join of the two
files is not a closed energy balance: it has no boundary or dissipation
channels. For the
supported cold, nondissipative solver, use `save_energy_budget` and the
`energy_synchronized.csv` output; see `groups/README.md` for its restrictions
and the 3% criterion relative to each run's actual initial total energy.

`W0 = 0.3 * M_cloud * V_max^2` is the initial cloud kinetic energy used as
the normalization reference; `pi`, `c`, `e`, `me`, `mp`, `h`, `cloud_W0`, and
the `cloud_*_node` plane indices are globals set by
`verification_common.lua`, not by anything in this directory.

**File archiving:**
The engine writes one `.dat` file per saved field quantity per time step.  A
long run produces thousands of files.  At each save step, `verification_diag.lua`
copies the relevant cross-section planes into `diag/` (one shell, `utils.copy_into`), then packs all `.dat` files
into a timestep-named `.7z` archive and removes the originals, keeping the
working directory clean.  Without 7-Zip on `PATH`, `utils.pack_dat_files` keeps
the `.dat` files unpacked in place.  The name is the step, and in a current run
everything inside stands at that step; in older runs the fields, and in the
oldest the particles and moments too, are half a step older than the name
suggests — see *Time integration* below, and read the frame time from
`opic_config.txt` rather than multiplying the step by `tau`.  The `t` column above is not affected: that
row is written after the step is finished.

---

### verification_bound_cond.lua

**Role:** Implements boundary condition updates for the staggered C-grid.

Provides `nonperturbed_*` functions that copy interior values into boundary
ghost cells, making the wall look like an undisturbed plasma (transparent /
open boundary).  The `nonperturbed_flow_*` variants additionally force boundary
cells to the background drift value to sustain a stationary inflow condition,
reading `backgr_charge_dens`/`backgr_vx/vy/vz`/`backgr_flow_boundary_cells_x/yz`
— globals set by `verification_common.lua`. The density is the charge one, not
the ion one, because the cells it overwrites were filled by deposition, which
weights every ion by its charge number.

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
| `utils.move_into(d, {p...})` | `(if not exist d mkdir d) & move /y p "d\"` per pattern | `mkdir -p d; mv -f p "d/"` per pattern |
| `utils.copy_into(d, {p...})` | the same with `copy /y` | the same with `cp` |

`move_into` and `copy_into` make the directory and handle every pattern in one
shell. Each `os.execute` starts a shell of its own, about 10 ms on Windows; the
save step used to start seven — the directory, then a copy and a delete per
pattern — 71 ms against 12 ms for the same files. Each pattern appends
`utils.DEVNULL`: a diagnostic step asks for patterns that may legitimately match
nothing, and the shell says so on stdout.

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

Fields and particles are staggered in time. Read across one step, from the
state the step opens with to the state it hands on; the mark shows where a save
step writes its files.

```
                                          save
                                            |
   B      n ------- n+1/2 ------------------+---------- n+1
   E                n+1/2 ------------------+
   r      n ------- n+1/2 ---------- n+1 ---+
   v      n ------------------------ n+1 ---+
   NP,UP  n ------- n+1/2 ---------- n+1 ---+
   Te     n --- n+1 ------------------------+
```

The ions are pushed once per step, at `n+1/2`: the positions drift half a step
on the velocities at `n`, the velocities take the whole step in the field
there, and the positions drift the other half on the new velocities. The field
the push sees is built from B at `n+1/2` and from ion moments standing there
too: the half-sum of the deposit at `n` and a trial deposit at `n+1`, made by
pushing copies of the particles in the field of the moments at `n` and then
thrown away. With cold electrons and no kappa drag the ion-field coupling is
then second order in `tau`. The warm-electron pressure, a Spitzer eta and the
kappa drag still lag by a first-order error. The induction keeps the field of the moments at `n`.

A frame named `n` holds everything at `n*tau`: B after the closing half of the
induction, the positions, moments, density and electron temperature after the
push, and E, Ue and eta rebuilt from that state for the frame alone and then put
back, so a save step does not change the run. Older runs differ in two stages.
Runs made between the time-centring of the push field and this change wrote the
frame between the two halves of the induction: B and E at `(n-1/2)*tau`, E being
the field the push saw, and the particles at `n*tau`. Runs older than the
time-centred push field put the particles and moments at `(n-1/2)*tau` as well.
`opic_config.txt` tells them apart: the line `frame particle time    step*tau`
appears from the first change on, and `frame field time       step*tau` from
the second. Analysis code should take a frame's time from these lines
rather than multiplying the step by `tau`. The `t` column of `energy.txt` is `step * tau`: that row is
written from `on_iteration_end`, after the corrector. A checkpoint holds the
state the step hands on, all of it at `(n+1)*tau` in the diagram's terms.

### Electron closure parameters (eta, chi, kappa)

The electron fluid is closed by three tunable coefficients, set via
`state.resistivity`/`state.electron_thermal_diffusivity`/
`state.kappa_friction`/`state.kappa_vacuum_gate` in the
`groups/` pipeline (see
`sim/lib/groups/sim_core.lua`), or as globals for cases built on
`verification_common.lua`.
A textbook-style guide with full derivations (`Eta_Chi_Kappa_Guide.md`) and
historical parameter notes (`M20D14_Analysis_Notes.md`, 2026-07-08 reference
entry) live in the development repository.
Example dimensional scales below are for the MA20/D14 article grid (h = 1.46 cm, tau = 1.04e-8 s, n0 = 1e15 cm^-3,
B0 = 100 G, Te_ref = 1 eV).

| Parameter | Units | Acts on | Mechanism |
|-----------|-------|---------|-----------|
| `resistivity` (+ Spitzer knobs) | s | B (diffusion), Te (Joule) | Magnetic diffusion; constant or dependent on temperature |
| `electron_thermal_diffusivity` | cm^2/s | Te | Electron heat transport |
| `kappa_friction` | dimensionless | B, Te, ion velocities | Coupled resistive field, electron heating and ion drag |

**eta — resistivity [s].**
Electron-ion collisions. Computed physically (Spitzer at `Te_ref` = 1 eV);
do not set by hand. Enters Ohm's law as `eta*(c/4pi)*curl(B)`
and Joule heating `dTe = eta*j^2*tau/(1.5*n*k_B)`. In the induction equation
it acts as magnetic diffusion with per-step diffusion number
`D = eta*c^2*tau_field/(4*pi*h^2)` (~0.04 at base_eta; `tau_field` is the
field step, which equals `tau` unless the case subcycles) — the grid-scale (2h)
checkerboard in B is damped by `|1 - 12*D|` ~ 0.52 per step, making eta the
main damper of grid-scale field noise. The explicit term requires D <= 1/6;
the engine caps eta at `eta_stab` (D = 0.1) automatically. The adaptive
scaling `eta = base_eta*(Te_ref/Te)^1.5` weakens damping at the hot
compressed front (Te > Te_ref -> eta down to 0.5-0.8x base_eta) exactly
at that front. This response alone does not identify the cause of cavity Q4.
Knobs:

- `Spitzer_eta_floor_mult = 1.0` — floor eta at base_eta; structurally binds
  only where Te > Te_ref (the front), leaves the cold cavity's adaptive
  behavior untouched. Its effect on Q4 must be measured on the cavity wall.
- `eta_constant = true` — constant eta everywhere (the eta(Te) law off;
  the engine receives `Spitzer_Te_ref = 0`). WARNING: the grid dump
  normalizes its Te column by that reference, so Te becomes `inf` in the
  dump (artifact, not physics).
- `Spitzer_Te_smooth_passes` — binomial smoothing of the Te fed to eta;
  measured to have no effect (the front eta deficit is a smooth trend over
  tens of cells, not single-cell noise).
- `hyper_resistivity` (eta4 [s*cm^2]) — separate k^4 induction filter
  outside Ohm's law; selectively damps 2h modes, particles never feel it.

**chi — electron heat conduction [cm^2/s].**
`electron_thermal_diffusivity`; physical Spitzer value for this regime is
`chi_e = 3.2*v_Te^2*tau_e = 1.93e5` (Te = 1 eV, n = 1e15, NRL formulary).
Solved by an implicit ADI/Thomas solver (`src/core/heat_solver.h`) —
unconditionally stable at any value; `<= 0` disables it entirely. What it
solves is `C_e dT/dt = div(C_e * chi * grad T)`, `C_e = max(ne, dens_cutoff)`:
the density factor stands on both sides because what moves is energy, not
temperature, and the face coefficient is the harmonic mean of the two cells,
so a cell at the density floor neither conducts nor lets heat through.
HISTORY: until 2026-07-28 the code multiplied the stated chi by
`clamp(Te/(eta + 1e-12), 1e-6, 100)`, a ratio that is not dimensionless and
that saturated at 100 for every case in the series. That multiplier is gone;
`chi` now means what it says. Results from `CHI_SPITZER` branches predating
the fix are runs at `100*chi`, not at the chi they state. Measured repeatedly
(CHI1E3, CHI_SPITZER, ETACONST_CHISPITZER): no effect on the m=4 mode — the mode lives in B/currents, chi only diffuses
Te, and the Te->eta(Te) path is a smooth large-scale trend that per-step
diffusion (~0.09 h^2/tau even with that old x100) barely changes.

**kappa — legacy-code-style interspecies friction (dimensionless).**
`kappa_friction` (analog of the legacy code's `xappa`). The field unit it is
measured against — the legacy code's h0, i.e. Bz0 — is not stated by the case:
`sim_core.lua` sends the ambient field for it, so the two agree by construction.
When `kappa_friction` > 0 this REPLACES the Spitzer eta model with the legacy
two-fluid friction closure — three channels as one package:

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
(physically `nu = kappa*Omega_ci ~ (m_e/m_i)*nu_ei`). These coefficient ratios
do not determine the cavity Q4; a same-regime comparison of cavity walls
and energy transfer is required. Treat the
kappa mode as a legacy-comparison control point, not a production
setting. Leave `eta_constant` unset with kappa: the branch ignores the
eta(Te) law anyway, and `eta_constant` would zero the Te reference that
still normalizes the Te dump column.

`kappa_vacuum_gate` (bool, off by default) confines the closure to the
rarefied cells it is usually turned on for. The mode damps the grid whistler
at any density — `gamma/omega = kappa*B_ref/B`, with `ne` cancelling exactly —
but the energy it takes, `eta*j^2 = kappa*B_ref*j^2/(c*e*ne)`, cancels with
nothing and goes where the current is, which is the dense wall of the cavity
rather than the emptied cavity itself. Measured on the KI-1 super-jet case of the development repository
(transverse field 300 G, kappa = 2 at B_ref = 300 G): 39% of the plume's initial energy left through that term, with
69-80% of the power in cells denser than the background, and the plume reversed
instead of forming a jet. The gate multiplies channels 1-3 by
`0.5*(1 - tanh((ne - 3*n0)/n0))`, `n0 = dens_cutoff` — the smooth shape used by
Amano, Higashimori & Shirakawa 2014 (JCP 275, 364) to switch on their vacuum
resistivity, centred at `3*n0` rather than on the floor itself because under the default
floor rule a floored cell is given exactly `dens_cutoff`, and a gate centred
there would halve eta in precisely the cells the closure is for. Under
`state.density_floor_rule = "local_cfl"` the floored value is worked out per
cell instead and the two no longer coincide, so the gate then sits at three
times a number that is not the floor. A
floored cell keeps 0.98 of its ungated eta, a background cell essentially none;
on KI-1 that takes the resistive drain to 12-26% of what it was (19% at the
peak of the dissipation rate). All three channels are gated by the same factor:
the Ohm's-law term and the ion drag cancel in the ion momentum equation, so
gating one alone would leave every ion under a net force that no friction
produces.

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

The staggering ensures that the ordinary discrete curl operators satisfy
`div(curl(E)) = 0` exactly, preventing spurious charge accumulation. The
optional transversely smoothed curl (`isotropic_curl`) is the exception: each
first difference carries a smoothing built from the two axes transverse to it,
the differences meeting in the divergence no longer cancel, and the monopole
content grows in proportion to the smoothing weight.
