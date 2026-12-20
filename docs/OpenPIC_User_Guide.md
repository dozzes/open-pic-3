# OpenPIC User Guide

OpenPIC has been tested on Windows 11 and Ubuntu 26.04 LTS.

## 1. Overview

OpenPIC is a hybrid particle-in-cell code for modeling ion kinetic dynamics in a magnetized plasma. Ions are represented by macroparticles, while electrons are treated as a massless fluid. The electromagnetic fields are advanced on a staggered C-grid, and the electric field is computed from a generalized Ohm's law.

The code is driven by Lua input files. A typical simulation directory contains the main physical setup, boundary-condition scripts, diagnostic settings, and a run script. The executable reads the Lua configuration, initializes particle groups and fields, advances the simulation, and writes grid and particle diagnostics.

## 2. Getting the Code

To check out the OpenPIC source, do the following:

```text
git clone https://github.com/dozzes/open-pic-3.git
cd open-pic-3
```

## 3. Build

OpenPIC can be built and run on Windows 11 and Ubuntu 26.04.

OpenPIC uses the CMake build system. To configure a build, do the following from the top-level source directory:

Windows:

```text
cmake -S . -B build
cmake --build build --config Release
```

The Release executable is produced at:

```text
build\bin\Release\open-pic.exe
```

### Linux (Ubuntu) Build

Install a compiler toolchain and CMake:

```bash
sudo apt update
sudo apt install -y build-essential cmake
```

Configure and build from the top-level source directory:

```bash
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build -j
```

The Release executable is produced at:

```text
build/bin/Release/open-pic
```

The Lua file path is relative to the current directory, not the repo root:

```bash
./build/bin/Release/open-pic sim/tasks/04_VERIFICATION/UNIFORM_EQUILIBRIUM/main.lua
```

Or run it from inside the case directory:

```bash
cd sim/tasks/04_VERIFICATION/UNIFORM_EQUILIBRIUM
/path/to/open-pic-3/build/bin/Release/open-pic main.lua
```

For an MPI-enabled Linux build, install OpenMPI first (or run
`tools/setup_mpi_linux.sh`), then reconfigure with `-DOPENPIC_ENABLE_MPI=ON`:

```bash
sudo apt install -y libopenmpi-dev openmpi-bin
cmake -S . -B build -DOPENPIC_ENABLE_MPI=ON
cmake --build build --config Release -j
```

See [§14, MPI Distributed Mode](#14-mpi-distributed-mode) for running MPI
builds and the tradeoffs of the replicated-grid model.

### CMake build options

The plain Release build shown above (no extra `-D` flags) is the production
build:

| Option | Default | Use for | Production impact |
|---|---:|---|---|
| `OPENPIC_BUILD_TESTS` | `OFF` | Builds `openpic_tests` and enables the CTest verification tests. | No effect on `open-pic`; adds a separate test executable. |
| `OPENPIC_ENABLE_MPI` | `OFF` | Builds the MPI-capable `open-pic_mpi`. Required for `-mpi`. | Adds the MPI dependency. Without `-mpi`, the executable uses the single-process path. |
| `OPENPIC_PARTICLE_AUTO_SCHEDULE` | `ON` | OpenMP schedule of the particle loops chosen at run time: guided below 24 threads, static at 24 and more; `OMP_SCHEDULE` overrides it. | The production setting. The schedule used is printed at startup. |
| `OPENPIC_PARTICLE_STATIC_SCHEDULE` | `OFF` | Fixes the particle-loop schedule to `schedule(static)` at build time. Takes effect only with `OPENPIC_PARTICLE_AUTO_SCHEDULE=OFF`. | A scaling experiment, not the production path. |
| `OPENPIC_BENCHMARK_TIMINGS` | `OFF` | Prints machine-readable stage timings (`OPENPIC_BENCHMARK_V1`): density reset, particle half and full steps, collection, finalization, diagnostics. | Profiling only; adds timer calls around the stages. |
| `OPENPIC_NATIVE_ARCH` | `ON` | GCC/Clang builds only (no effect on MSVC, which always builds with `/arch:AVX2`): adds `-march=native`. | Maximizes throughput but makes the binary's numerical results machine-dependent. Disable for verification/validation runs that must reproduce bit-for-bit across hosts. |
| `OPENPIC_LLVM_OPENMP_LIBRARY` | `libomp` | MSVC builds: LLVM OpenMP import library name or absolute path. | The DLL must come from the same toolset. |

MPI build on Windows:

```text
cmake -S . -B build-mpi -DOPENPIC_ENABLE_MPI=ON
cmake --build build-mpi --config Release
```

MPI build on Linux:

```bash
cmake -S . -B build-mpi \
  -DCMAKE_BUILD_TYPE=Release \
  -DOPENPIC_ENABLE_MPI=ON
cmake --build build-mpi -j
```

Timing build. Windows (`^` continues the line in cmd.exe):

```text
cmake -S . -B build-timings ^
  -DOPENPIC_BENCHMARK_TIMINGS=ON ^
  -DOPENPIC_ENABLE_MPI=OFF
cmake --build build-timings --config Release
```

Linux (`\` continues the line in the shell):

```bash
cmake -S . -B build-timings \
  -DCMAKE_BUILD_TYPE=Release \
  -DOPENPIC_BENCHMARK_TIMINGS=ON \
  -DOPENPIC_ENABLE_MPI=OFF
cmake --build build-timings -j
```

Do not mix timing builds with production baselines.

### Runtime OpenMP setting

`OMP_NUM_THREADS` is not a CMake option. It is a runtime environment variable
that controls how many OpenMP worker threads the executable uses.

Windows:

```text
set OMP_NUM_THREADS=16
build\bin\Release\open-pic.exe main.lua
```

Linux:

```bash
export OMP_NUM_THREADS=16
build/bin/Release/open-pic main.lua
```

On a 24-thread workstation, `16` is the recommended setting. `24` is a bit
faster but uses the CPU less efficiently.

### Build and run C++ verification tests

OpenPIC has a lightweight C++ verification test executable that does not depend
on GoogleTest or other external test frameworks. It is disabled by default.
Enable it with the following commands:

```text
cmake -S . -B build-tests -DOPENPIC_BUILD_TESTS=ON
cmake --build build-tests --config Release --target openpic_tests
ctest --test-dir build-tests -C Release --output-on-failure
```

The test target is `openpic_tests`. Its checks include:

- **Particle push:** Boris pusher against the analytic velocity update in
  uniform fields.
- **Deposition/gather:** CIC, NGP and TSC deposit/gather consistency on the
  staggered grid, weight conservation and partition of unity.
- **Field solvers:** FDTD curl dispersion symbol; div(B) preservation by the
  Faraday update; PSTD plane-wave Faraday derivative; the field substep and
  time-integrator paths.
- **Ohm's law operators:** the work identities of the paired operators and
  their native configuration guards.
- **Electron closures:** resistivity, heat solver and closure validation.
- **Checkpoint:** a resumed run reproduces the uninterrupted run bit for bit.
- **Infrastructure:** grid index/centering conventions; RNG utilities; MPI
  serial-mode defaults; single-process `simulate()` smoke runs.

Some tests read fixtures from `tests/fixtures/`; the build passes the source
directory to the executable, so run it through `ctest` or from the build tree.

### Run verification benchmark tasks

All cases run through one script (Windows). It runs each case in a fresh
directory `VV_<case>_<stamp>` next to the case, checks the result and ends with
a Summary table; `-KeepArtifacts` keeps the run directories, which the report
below needs:

```text
powershell -NoProfile -ExecutionPolicy Bypass -File tools\Run-VerificationBenchmarks.ps1 -KeepArtifacts
```

`-Case <name>[,<name>...]` runs only the named cases (the names are those in
the table below); `-OpenPic <path>` picks the executable (default:
`build\bin\Release\open-pic.exe`, then `build-tests\bin\Release\open-pic.exe`).
The whole set takes about 8 minutes; the runner prints the cases with their
expected times first, and the case number and the time left before each case.
It checks every case against its criterion: the uniform-equilibrium and the
two div B cases itself, the inflow case through
`tools/verify_inflow_density.py`, and the magnetosonic and whistler cases
through the report script below, run on that one case (so the runner needs
the report's Python packages). The convergence order of
`whistler-dispersion-fine` is measured against `whistler-dispersion-coarse` of
the same set, so `-Case` must name both.

At the end the runner adds the report pages of the other cases, so the
report of the set, an HTML page per case (setup, criterion, PASS/FAIL, plots,
animations), lists all 10 cases in its index at
`sim\tasks\04_VERIFICATION\VV_report_<stamp>\index.html`. The report script
builds it again from the run directories, which the runner keeps only with
`-KeepArtifacts`:

```text
python tools\make_verification_report.py sim\tasks\04_VERIFICATION
```

It needs Python with numpy, scipy, pandas, matplotlib and Pillow, and `7z` on
PATH if the runs packed their whole-grid dumps into `<step>.7z`. A case run by
hand in its own directory is added with `--extra <name>=<case directory>`.

`ION_BEAM_UNSTABLE` is run this way: it takes about 8 minutes, as long as the
rest of the set, so the runner leaves it out. After the run in its directory:

```text
python tools\make_verification_report.py sim\tasks\04_VERIFICATION --extra ion-beam-unstable=sim\tasks\04_VERIFICATION\ION_BEAM_UNSTABLE
```

With no runner set next to it, the report goes to
`sim\tasks\04_VERIFICATION\VV_report_manual\index.html`.

A single case can also be run by hand from its directory:

Windows:

```text
cd /d sim\tasks\04_VERIFICATION\UNIFORM_EQUILIBRIUM
..\..\..\..\build\bin\Release\open-pic.exe main.lua
```

Linux:

```bash
cd sim/tasks/04_VERIFICATION/UNIFORM_EQUILIBRIUM
../../../../build/bin/Release/open-pic main.lua
```

All cases are single-process only (`verify.run()` enforces this).

### Verification tasks

What each case under `sim/tasks/04_VERIFICATION/` checks. The `main.lua`
header of each case gives the derivation and the measured numbers behind its
criterion.

| Runner name | Directory | Setup | Criterion |
| --- | --- | --- | --- |
| `uniform-equilibrium`, `-ngp`, `-tsc` | `UNIFORM_EQUILIBRIUM`, `_NGP`, `_TSC` | Uniform plasma at rest in a uniform `Bz0`, 17³ nodes, 4 steps; default CIC, `ScatterAlg.NGP` and `ScatterAlg.TSC` particle shapes | Runner: \|NP_mean − 1\|, rms NP error, rms ion velocity, rms E and max \|div B\| all ≤ 5·10⁻² in normalized units |
| `linear-magnetosonic` | `LINEAR_MAGNETOSONIC` | Fast wave across `B0 = 100 G`, k·d_i = 0.283 (16 cells per wavelength), 129×12×12 nodes, 2250 steps (two periods) | Runner and report: frequency fitted to B_z(t) at the box centre within 0.5 % of the Standard scheme's discrete frequency ω_d, which is 3.48 % below k·V_A |
| `linear-magnetosonic-pair2` | `LINEAR_MAGNETOSONIC_PAIR2` | The same wave with `ohm_law = OhmLaw.Pair` (Pair2) and its CompatibleQuadratic particle shape | Runner and report: within 0.5 % of Pair2's discrete frequency, 2.37 % below k·V_A |
| `field-loop-divb` | `FIELD_LOOP_DIVB` | Weak field loop on `Bz0` carried by a uniform flow, 33³ nodes, 8 steps | Runner: max \|div B\| ≤ 10⁻³ at the last step |
| `orszag-tang-2d` | `ORSZAG_TANG_2D` | Small-amplitude Orszag-Tang-type field and flow on a guide field, 33³ nodes, 8 steps; linear, so not the nonlinear vortex problem | Runner: max \|div B\| ≤ 10⁻³ at the last step |
| `inflow-density-conservation` | `INFLOW_DENSITY_CONSERVATION` | Field-free plasma drifting along x through a 21-node box, injected at the inflow wall, 2000 steps | Runner and report: density at the box centre within 2 % of the background after 3 warm-up records (`tools/verify_inflow_density.py`) |
| `whistler-dispersion-coarse` | `WHISTLER_DISPERSION/COARSE` | Circularly polarized seed on `Bz0`, k·d_i = 0.5, h = 2·d_i, 12×12×45 nodes, 500 steps; the seed excites the whistler and the ion-cyclotron wave | Runner and report: both frequencies of a two-line fit within 0.1 % of the Standard scheme's discrete ones (the cold-plasma relation with k → (2/h)·sin(kh/2)) |
| `whistler-dispersion-fine` | `WHISTLER_DISPERSION/FINE` | The same at h = d_i, 12×12×89 nodes | Runner and report: as COARSE, and the convergence order to the cold-plasma relation between COARSE and FINE in 1.5–2.5 on both lines |
| `ion-beam-unstable` (by hand, not in the runner) | `ION_BEAM_UNSTABLE` | Cold beam, V_b = 10 V_A and density fraction 0.05, through a cold core at rest along `B0`; 189×12×12 nodes, h ≈ d_i, four wavelengths of the fastest mode (\|k\|·d_i = 0.134), seed 10⁻⁵ B0; the box is open along the beam, which leaves at +x and is injected fresh at −x; 6000 steps = 30/Ω_ci, about 8 minutes | Report: growth rate of the fastest mode on the last wavelength, fitted over Ω_ci·t = 5 … x/V_b (before the fresh beam reaches it), within 5 % of γ = 0.298 Ω_ci of the linear initial-value solution with the same seed (`docs/model/ion_beam_instability_derivation.tex`) |

The discrete-frequency criteria hold the scheme's known dispersion error at its
present level: a change of the scheme that moves the frequencies by more than
the bound fails the case. For diffing a run's output against a stored baseline
instead of an analytic expectation, see
[Regression testing](#regression-testing) below.

### Regression testing

Besides `ctest` (unit-level, checks physics kernels in isolation) and the
verification benchmark suite above (checks whole runs against analytic or
qualitative expectations), OpenPIC ships tools that diff the actual grid
output of two runs against each other. This is the tool to use when you want
to confirm that a code change did not silently alter results — for example,
after a refactor that is supposed to be behavior-preserving.

Compare all `*grd*.dat` files under two run directories, cell by cell, within
an absolute/relative tolerance.

Windows:

```text
powershell -ExecutionPolicy Bypass -File tools\Compare-GridOutputs.ps1 -RunA path\to\run_a -RunB path\to\run_b
```

`tools/compare_grid_outputs.py` is a Python port of the same tool, for Linux,
macOS, or Windows with Python installed:

```bash
python tools/compare_grid_outputs.py path/to/run_a path/to/run_b --atol 1e-10 --rtol 1e-8
```

Both report per-file `PASS`/`FAIL` with the maximum absolute/relative
deviation and its location, and exit non-zero on any mismatch, so they can be
used as a CI gate.

`tools\Compare-BaselineAfterFix.ps1` wraps the same comparison around a
before/after workflow: it backs up the existing `diag/` output of a case,
re-runs the case with the freshly built executable, diffs the new output
against the backup, and reports the result. It defaults to a case path that
lives in the (non-public) examples set — pass `-CaseDir` to point it at a
case that exists in this repository, e.g.
`sim\tasks\04_VERIFICATION\UNIFORM_EQUILIBRIUM`.

For MPI-specific regression checks (single-process output vs. MPI output),
see `tools\Run-MpiTaskGridChecks.ps1` in [§14, Regression Testing
MPI](#regression-testing-mpi).

## 4. Hardware Requirements

OpenPIC keeps the full field grid and the full macroparticle set in memory
(no out-of-core or streaming I/O), so RAM is the resource most likely to
limit problem size. Two structures dominate:

- **`Particle`** (one macroparticle): position, velocity, weight, group id —
  cache-line aligned to 64 bytes. Memory for particles scales as
  `N_particles x 64 bytes`, independent of grid size or thread count.
- **grid node** (`Cell`): density, `B`, `E`, `UE`, `UP`, and their face/edge
  companions — roughly 150 bytes per node (exact value depends on compiler
  padding). Memory for the grid scales as `N_cells x ~150 bytes`.

OpenMP scatter uses one thread-private density accumulator (`~56 bytes` per
node) per worker thread to avoid write races, so grid-related memory also
scales with `OMP_NUM_THREADS`:

```text
grid_bytes ~= N_cells * (150 + 56 * OMP_NUM_THREADS)
particle_bytes ~= N_particles * 64
total_bytes ~= grid_bytes + particle_bytes
```

Worked example: a 100x100x100 grid (1e6 cells) with `OMP_NUM_THREADS=16` and
10 million macroparticles:

```text
grid:      1e6 * (150 + 56*16)  ~= 1.05 GB
particles: 1e7 * 64             ~= 0.64 GB
total                           ~= 1.7 GB
```

This is a lower bound on the working set (core simulation state only; it
excludes the executable, Lua runtime, OS overhead, and diagnostic I/O
buffers) — treat it as an order-of-magnitude planning figure, not an exact
budget. In [MPI mode](#14-mpi-distributed-mode) the grid is replicated on
every rank (multiply `grid_bytes` by rank count), while particle memory is
divided across ranks.

For thread-count-vs-wall-time trade-offs (as opposed to memory), see
[OpenMP Performance Testing](#13-openmp-performance-testing).

## 5. Run Directory Layout

A case is a directory holding one `main.lua`. The case is launched from that
directory, because the relative entries the deck adds to `package.path`
(`../../../lib/groups/?.lua;../../../lib/?.lua`) are resolved against the
current directory. The shared library in `sim/lib/` is not copied into the
case.

A finished run leaves these files beside `main.lua`:

```text
lua_params.txt       every derived and stated parameter, as the run used it
opic_config.txt      the engine's own configuration dump
energy.txt           normalized energy balance
energy_kin.txt       particle kinetic energy per group, per save step
div_b.txt            div(B) history (with save_divb_diagnostics = true)
whistler_margin.txt  whistler stability margin
opic_trace.log       engine trace (opic_trace_<rank>.log under MPI)
checkpoint.opic      written only by a session stopped with -stop-at/-stop-after
diag/                grid slices and particle files
```

The grid slices are named `{group}_{x|y|z}_{node}_grd_{step}.dat`, for example:

```text
diag/all_z_27_grd_0000.dat
diag/backgr_z_27_grd_0000.dat
diag/cloud_z_27_grd_0000.dat
```

`all_*` files contain moments of all particles; `backgr_*` and `cloud_*` (the
group names the case chose) contain the moments of one group. A case that asks
for the whole box (`grid_output = "volume"`) gets one
`{group}_xyz_grd_{step}.dat` per group, packed into `<step>.7z` at each save
step.

## 6. Lua Configuration

OpenPIC simulations are configured entirely in Lua; there is no other input
format. Two workflows exist:

- **Production workflow** (`require("sim_core").run(state)`, modules in
  `sim/lib/groups/`): used by the cases in `sim/tasks/MPI_Tests/` and in the
  examples submodule. The case fills one table, `state`, with the physical
  setup; the library derives the grid step, the time step and the box from it.
  The full reference is [sim/lib/groups/README.md](../sim/lib/groups/README.md);
  the field list with defaults is `sim/lib/groups/state_schema.lua`.
- **Verification workflow** (`require("verification_common").run({...})`, in
  `sim/tasks/04_VERIFICATION/lib/verification_common.lua`): used by the test
  cases under `sim/tasks/04_VERIFICATION/`. The grid step `h` and the node
  count are direct inputs; `tau` is computed from the stability limits unless
  `tau` is given. This workflow is single-process only. A minimal example is
  in [Configuration](../README.md#configuration).

The rest of this section describes the production workflow.

### A complete case

```lua
package.path = package.path .. ";../../../lib/groups/?.lua;../../../lib/?.lua"
local cgs = require("cgs")

local state = {}

state.case_name          = "MA2_D44_UNIF_THERM"
state.magnetic_field     = { B0 = { x = 0.0, y = 0.0, z = 100.0 } }  -- Gauss
state.magnetic_field_alg = MagneticFieldAlg.FDTD
state.electrons          = "thermal"
state.h_over_RL          = 0.1          -- ten cells per beam Larmor radius

state.groups = {
    {
        name = "cloud", role = "beam",
        mi = 1 * cgs.mp, Z = 1,
        macro_on_step = 3, macro_packing = "lattice", jitter_enabled = false,
        config = {
            geometry      = "ellipsoid",
            particles_num = 6.0e+18,      -- physical ions
            Ma            = 2.0,          -- surface speed / V_A0
            Rx = 5.76, Ry = 5.76, Rz = 5.76,  -- semi-axes [cm]
        },
    },
    {
        name = "backgr", role = "background",
        mi = 1 * cgs.mp, Z = 1,
        macro_on_step = 1, macro_packing = "lattice", jitter_enabled = false,
        config = {
            geometry = "uniform_lattice",
            density  = 1.0e+15,           -- ions per cm^3
            flow_Ma  = { x = 0.0, y = 0.0, z = 0.0 },
        },
    },
}

local physics = require("physics")
physics.derive_scales(state)   -- h, tau, V_A0, Larmor and braking radii

state.braking_times   = 0.8    -- run length in braking times of the beam
state.save_time_steps = 10

require("sim_core").run(state)
```

This is `sim/tasks/MPI_Tests/MA2_D44_UNIF_THERM/main.lua` without its step cap.

### What the case states, and when

Every engine setting goes through `state`. The schema rejects a field it does
not know, so a misspelt setting stops the run before it starts instead of being
ignored. Writing to `pic_parameters` after `run()` is an error.

Fields that the scale derivation reads (`groups`, `magnetic_field`,
`magnetic_field_alg`, `electrons`, the grid step, `tau_factor`,
`field_substeps`) are stated before `physics.derive_scales(state)`; changing
one of them afterwards is refused. The run length can be stated only after the
derivation, because the braking time exists only then. All other fields may be
set at any point before `run(state)`.

### Scenario fields

| Field | Default | Meaning |
|---|---|---|
| `case_name` | required | Label written to the logs |
| `groups` | required | List of particle groups, see [Particle Groups](#8-particle-groups) |
| `magnetic_field` | required | Ambient field block: `{ B0 = {x=,y=,z=} }` for a uniform field, or a `shape` (`dipole_pole`, `dipole_equator`, `planet_dipole`, `planet_dipole_imf`, `center_magnetic_dipole_field`, `coils`) with its own fields |
| `magnetic_field_alg` | required | `MagneticFieldAlg.FDTD` (reference) or `MagneticFieldAlg.PSTD` (experimental) |
| `electrons` | required | `"cold"`, `"thermal"` or `"isothermal"`, see [Electron Model](#7-electron-model) |
| `h_over_RL`, `h_over_di`, `h` | one is required | The grid step as a fraction of the smallest beam Larmor radius, as a multiple of the background ion inertial length, or in cm |
| `braking_times` or `duration` | one is required | Run length in braking times of the first-braking beam, or in seconds |
| `nodes_x`, `nodes_y`, `nodes_z` | derived | Odd node counts; all three are stated together or none. When omitted the box is the smallest cube that holds the farthest-reaching plasma for the stated duration |
| `max_time_steps` | none | Cap on the step count for test runs; the environment variable `OPENPIC_MAX_STEPS` sets the same cap without editing the deck |
| `tau_factor` | `0.2` | Safety factor of the time step |
| `field_substeps` | `1` | Field advances per ion half step, an integer or `"auto"` (the smallest count that removes the whistler limit from the ion step) |
| `field_time_integrator` | engine default | `FieldTimeIntegrator.MidpointPredictorCorrector` or `FieldTimeIntegrator.SSPRK3` |
| `scatter_alg` | `ScatterAlg.Standard` | Particle shape for deposit and gather: `Standard` (CIC), `NGP` or `TSC` |
| `ohm_law` | `OhmLaw.Standard` | Spatial form of the motional term of Ohm's law: `OhmLaw.Standard` or `OhmLaw.Pair` (the face-pair midpoint operator; with it `scatter_alg = ScatterAlg.Standard` becomes `CompatibleQuadratic`, while `NGP` and `TSC` are kept) |
| `density_floor` | `0.3` | Smallest density a cell may hold, as a fraction of the background |
| `density_floor_rule` | `"min_density"` | `"min_density"` (one floor for the run) or `"local_cfl"` (per-cell floor from the Alfvén Courant condition) |
| `freeze_empty_cell_field` | `true` | Zero E on the faces of a floored cell, which freezes B there |
| `resistivity` | closure value | Constant resistivity term of Ohm's law |
| `hyper_resistivity` | `0` | Coefficient of the fourth-order magnetic damping applied once per ion step |
| `electron_thermal_diffusivity` | `0` | Electron heat diffusivity (thermal electrons only) |
| `grid_output` | `"z"` | What a save step writes: `"z"`, `"xz"`, `"z=120"`, `"volume"`, a list of these, or `"none"` |
| `save_time_steps` | `10` | Save every N steps; the last step is always saved |
| `save_particle_diagnostics` | `true` | Master switch for the per-group particle files |
| `save_energy_budget` | `false` | Native particle/field work ledger (restricted to the configurations listed in the groups README) |
| `save_divb_diagnostics` | `false` | div(B) history in `div_b.txt` |
| `random_seed` | `42` | Seed of the particle jitter |
| `verbosity_level` | `1` | Console output, see [Console verbosity](#console-verbosity) |

The Spitzer controls (`Spitzer_eta_floor_mult`, `Spitzer_eta_ceil_mult`,
`Spitzer_Te_smooth_passes`, `eta_constant`), the explicit
`resistive_closure` table, the kappa friction closure (`kappa_friction`,
`kappa_vacuum_gate`), the curl modifications (`isotropic_curl_enabled`,
`curl_grid_filter_*`), the Pair option `ohm_pair_axial_isotropy`
and the remaining diagnostics are described in
[sim/lib/groups/README.md](../sim/lib/groups/README.md). Which of these
settings may be combined is decided in `Parameters::is_valid`
(`src/config/config.cpp`): some pairs are refused, some are warned and ignored.

### Algorithm selection

The particle shape is chosen per run and is used for both deposit and gather on
every staggered component:

```lua
state.scatter_alg = ScatterAlg.TSC
```

`ScatterAlg.Standard` (CIC) is the default. A sub-cell translation of a beam
relative to the grid is a property of the beam (`config.center_shift_h`, in
cells), so it can be combined with any shape.

The magnetic-field update is selected as:

```lua
state.magnetic_field_alg = MagneticFieldAlg.FDTD
-- or
state.magnetic_field_alg = MagneticFieldAlg.PSTD
```

Use FDTD as the reference production method unless a PSTD-specific comparison
is being performed.

### PSTD status

`PSTD` is currently an experimental/research solver, not the default production
path. It is useful for controlled comparisons against FDTD numerical dispersion
because it replaces the finite-difference curl with a spectral derivative.

Important limitations:

- PSTD uses global FFTs and is therefore non-local.
- PSTD usually requires a smaller time step than FDTD production tasks.
- In MPI replicated-grid mode, every rank performs the full FFT on the full
  grid, so PSTD is not a good production MPI solver.
- PSTD has kernel-level verification coverage, but not yet a full production
  benchmark suite.

Current automated guard:

```text
openpic_tests: pstd_plane_wave_Faraday_derivative
```

This unit test initializes a sinusoidal `Ez(y + h/2)` mode and checks that the
PSTD Faraday half-step updates `Bx` with the analytic spectral derivative. The
case `sim/tasks/MPI_Tests/MA2_D44_UNIF_COLD_PSTD` runs PSTD for two steps in the
serial-versus-MPI check; it compares two runs of the same solver and does not
validate PSTD against FDTD.

### Launching the run

```text
open-pic [-mpi] [-check-input] [-stop-at HH:MM | -stop-after HOURS] [-stop-after-step N] [-resume] main.lua
```

| Option | Meaning |
|---|---|
| `-mpi` | Run under MPI (launch with `mpiexec`/`mpirun`) |
| `-check-input` | Execute and validate the setup, then exit without time steps |
| `-stop-at HH:MM` | At that local time finish the step, write `checkpoint.opic` and exit |
| `-stop-after HOURS` | The same, that many hours after the start |
| `-stop-after-step N` | The same, after step N of the run |
| `-resume` | Continue from `checkpoint.opic` in the current directory |

With a stop or resume option, Ctrl+C writes the checkpoint after the current
step; a second Ctrl+C exits at once. A resumed run makes the same steps the
uninterrupted run would have made. The resume reruns the case script and
refuses to continue if the configuration differs in anything other than the
number of steps, or if the executable or a Lua module loaded from a file has
changed. Checkpointing is not available with `-mpi`.

`require("sim_core").run(state)` validates `state`, builds the grid, registers
the callbacks, prepares the parameter log, places the particles, initializes the
field and then starts the time loop.

### Console verbosity

`state.verbosity_level` controls per-step console output only; it has no effect
on diagnostic files. Only MPI rank 0 prints.

| Level | Output |
|-------|--------|
| **0** | Silent |
| **1** (default) | A single-line progress bar (percent, elapsed, ETA, step/s), redrawn in place on a terminal |
| **2** | Level 1, plus a `print_tm()` timer line after each named phase (field solve, particle push, etc.) — for profiling |

Level 1:

```text
  [===========================>]  94.74%  270/285  elapsed 08:15  ETA 00:27  0.5 step/s
```

Level 2 additionally prints lines like this between progress updates:

```text
 366 sec: move_particles_half_time
```

## 7. Electron Model

The electrons are a massless fluid. The case names the closure they are carried
with:

```lua
state.electrons = "cold"        -- no electron pressure, Te = 0, no resistivity
state.electrons = "thermal"     -- a 1 eV fluid with Spitzer resistivity and the
                                -- electron pressure gradient that goes with it
state.electrons = "isothermal"  -- Te = electron_temperature_eV everywhere for the
                                -- whole run: pressure gradient k_B Te grad n, no
                                -- energy equation, only the resistivity stated
state.electron_temperature_eV = 10.0   -- read by "isothermal" only
```

The closure supplies the resistivity a case leaves unstated: zero for cold
electrons, the Spitzer value for thermal ones. A case may state its own
`resistivity` with either closure; the usual reason is a resistivity sized on
the cell to remove a current layer thinner than the grid, not a physical
collision rate.

For thermal electrons the heat diffusivity is a separate setting and is zero
unless stated:

```lua
state.electrons = "thermal"
state.electron_thermal_diffusivity = 0.0
```

A negative resistivity, diffusivity or friction coefficient is refused. The
Spitzer bounds, the temperature smoothing and the kappa friction closure are
described in [sim/lib/groups/README.md](../sim/lib/groups/README.md).

## 8. Particle Groups

Particle groups are the entries of `state.groups`. Each group has two levels.
The top level states the ion species and how it is sampled; `config` states the
physical state the group starts in.

| Group field | Meaning |
|---|---|
| `name` | Label for logs and output files |
| `role` | `"background"` (exactly one group; sets V_A0, c/ω_pi and the normalizations; open walls) or `"beam"` (any number; placed at the box center) |
| `mi`, `Z` | Mass of one physical ion in grams, and its charge state |
| `macro_on_step` | Macroparticles per cell edge |
| `macro_packing` | `"lattice"` (default) or `"shells"` |
| `jitter_enabled` | Random offset of up to half the macroparticle spacing |
| `save_particles` | Write this group's particle file on save steps |
| `config` | Initial state, see below |

| `config` field | Group | Meaning |
|---|---|---|
| `geometry` | all | `"ellipsoid"` or `"cone"` (beam), `"uniform_lattice"` (background) |
| `temperature_eV` | all | Ion temperature; zero by default |
| `particles_num` | beam | Number of physical ions |
| `Ma` | beam | Speed in units of V_A0 (surface speed for radial motion) |
| `Rx`, `Ry`, `Rz` | beam | Semi-axes in cm |
| `motion` | beam | `"radial"` (default, homologous expansion) or `"directed"` |
| `axis` | beam | `"x"`, `"y"`, `"z"`, optionally signed; default `"z"` |
| `cone_tip_ratio` | beam | Cone only: tip cross-section relative to the base |
| `center_shift_h` | beam | `{x=,y=,z=}` sub-cell shift off the box center, in cells |
| `density` | background | Ions per cm³ |
| `flow_Ma` | background | Drift velocity in units of V_A0, `{x=,y=,z=}` |

Beam shapes, soft edges and deliberate mode seeds are described in
[sim/lib/groups/README.md](../sim/lib/groups/README.md).

## 9. Boundary Conditions

Boundary conditions are implemented as Lua callbacks called from C++. The
production workflow registers them in `sim/lib/groups/callbacks.lua` and
`sim/lib/groups/bound_cond.lua`; the case does not write them. They find the
background group by its role, not by its name.

```lua
on_set_boundary_NP()
on_set_boundary_UP()
on_set_boundary_UE()
on_set_boundary_EF()
on_set_boundary_MF()
on_set_boundary_Te()
on_set_boundary_eta()
```

Group-specific callbacks receive the group name:

```lua
on_set_boundary_group_NP(density_grid, group_name)
on_set_boundary_group_UP(density_grid, group_name)
```

Important convention:

- `NP`, `Te`, and `eta` are cell-centered.
- `Ex`, `UEx`, and `UPx` are X-face-centered.
- `Ey`, `UEy`, and `UPy` are Y-face-centered.
- `Ez`, `UEz`, and `UPz` are Z-face-centered.
- `Bx`, `By`, and `Bz` live on grid edges.

Lua boundary conditions should set physical values. In particular, `NP` should be set as a physical density, not as `density * cell_volume`. The C++ finalization pipeline normalizes particle weights before calling the final `NP` boundary condition.

## 10. Stationary and Flowing Backgrounds

A stationary background has a zero drift:

```lua
config = { geometry = "uniform_lattice", density = 1.0e+15,
           flow_Ma = { x = 0.0, y = 0.0, z = 0.0 } }
```

A flowing background along X is selected by:

```lua
config = { geometry = "uniform_lattice", density = 1.0e+15,
           flow_Ma = { x = 7.25, y = 0.0, z = 0.0 } }
```

For a flowing background, background particles are replenished at the inflow
boundary. Injection is implemented for X-directed flow. A background with a
nonzero `temperature_eV` is refilled through all faces.

## 11. Diagnostics

Grid and particle diagnostics are tab-separated text with one header row
(`std::ofstream`/`fwrite`); there is no HDF5, VTK or comma-separated output.
Files are written into `diag/` inside the run directory, one file per
group/plane/snapshot. The checkpoint (`checkpoint.opic`) is the only binary
file, and only the same executable reads it.

### Dump frequency

A dump is written on time step `n` whenever `n % save_time_steps == 0`, plus
always on the final step. `save_time_steps` is a field of `state` (production
workflow) or of `verify.run({...})` (verification workflow).

### Grid files

Naming: `{group}_{x|y|z}_{node}_grd_{step}.dat` for a slice, and
`{group}_xyz_grd_{step}.dat` for the whole box (`grid_output = "volume"`). For
example, `all_z_27_grd_0000.dat` is the Z = 27 slice of the `all` group at step
0. `{step}` is zero-padded to the width of the step count. `{group}` is `all`
for the moments of all particles, or a group name for the moments of one group.

A bare direction in `grid_output` (`"z"`) cuts the slice through the center of
the first beam, or through the box center when there is no beam; `"z=120"`
names the node.

Column layout (one header row, then one row per grid node):

```text
X Y Z NP B Bx By Bz E Ex Ey Ez div(E) UP UPx UPy UPz Ma UE UEx UEy UEz Te_K c_Wpi
```

The components are interpolated to the node, so the moduli `B`, `E`, `UP` and
`UE` are lengths of vectors at one point.

- `NP`: ion density normalized by the reference density.
- `B`, `Bx`, `By`, `Bz`: magnetic field normalized by the reference field.
- `E`, `Ex`, `Ey`, `Ez`: electric field normalized by the reference field scale.
- `div(E)`: diagnostic normalized as `div(E)/(E_scale/L_scale)`.
- `UP`: ion fluid velocity; `Ma` is the local Alfvén Mach number.
- `UE`: electron fluid velocity.
- `Te_K`: electron temperature in kelvin.
- `c_Wpi`: local ion inertial length normalized by the length scale.

For boundary checks, inspect the first and last saved grid layers in `X` and `Y`. In a stationary-background cold-electron run, edge `NP` should remain close to unity and edge `UPx` should remain close to zero.

### Particle files

Naming: `{group}_parts_{step}.dat`, written for a group with
`save_particles = true` while `save_particle_diagnostics` is on. Columns, with
one header row:

```text
X Y Z V Vx Vy Vz B Bx By Bz E Ex Ey Ez
```

(position, speed and velocity components, field magnitude and components at
the particle's position). Inactive (removed or absorbed) particles are skipped,
so the row count can be less than the particle count at `t = 0`.

Marker-particle files (`{marker_set}_markers_{step}.dat`, for particles tracked
individually via `MarkerParticles`) use the same columns and header.

### Tools

- `tools\Compare-GridOutputs.ps1` / `tools\compare_grid_outputs.py` — diff
  grid files between two runs; see [Regression testing](#regression-testing).
- `tools\Compare-BaselineAfterFix.ps1` — before/after regression wrapper
  around the same comparison; see [Regression testing](#regression-testing).
- `tools\Run-MpiTaskGridChecks.ps1` — compares single-process output against
  MPI output for the same case; see [Regression Testing
  MPI](#regression-testing-mpi).
- `tools\Run-VerificationBenchmarks.ps1` — runs the verification cases and
  unpacks their archived grid steps.

There is no bundled plotting tool; the `.dat` files are read with any tool that
accepts a whitespace-delimited table with a header row, e.g. `numpy.loadtxt`
with `skiprows=1` or `pandas.read_csv(sep="\s+")`.

## 12. Recommended Simulation Cases

Start with `sim/tasks/examples/01_BASELINE/MA2_D44_UNIF_COLD_LOWRES`, which is
deliberately coarse and short. The other example cases are production-sized;
see [Example Cases](../README.md#example-cases).

For a study of one closure parameter, keep the grid, the time step and the
particle sampling fixed and vary that one field of `state`. For the electron
heat diffusivity, for example:

```text
Case A: electrons = "cold"
Case B: electrons = "thermal", electron_thermal_diffusivity = 0
Case C: electrons = "thermal", electron_thermal_diffusivity = 1e-12 * h^2 / tau
Case D: electrons = "thermal", electron_thermal_diffusivity = 1e-11 * h^2 / tau
Case E: electrons = "thermal", electron_thermal_diffusivity = 5e-11 * h^2 / tau
Case F: the case of interest with a flowing background
```

Case A is the reference. `h` and `tau` are available in `state` after
`physics.derive_scales(state)`.

## 13. OpenMP Performance Testing

OpenMP scaling should be measured with deterministic particle placement and minimal diagnostics. There is currently no automated scaling harness bundled with this repository; measure scaling manually by running the same task at increasing `OMP_NUM_THREADS` and comparing wall time, optionally with a build configured with `OPENPIC_BENCHMARK_TIMINGS=ON` for per-stage timing (see [CMake build options](#cmake-build-options)).

On the measured 24-logical-thread workstation, the particle half-step continues to scale up to 24 threads, but whole-run wall time saturates much earlier. `OMP_NUM_THREADS=16` is the current recommended default for efficient workstation runs; `24` gives the shortest measured wall time but with poor CPU efficiency. There is no `docs/performance/` report checked into this repository yet backing that number — treat it as a rule of thumb pending a re-measurement.

## 14. MPI Distributed Mode

### Overview

OpenPIC supports distributed execution via MPI using a **replicated-grid / distributed-particles** model. Each MPI process holds a complete copy of the simulation grid. Particles are split evenly across processes. After each push-and-scatter step, density moments are summed across all processes so that every process arrives at the same grid state and can advance the fields independently.

This model is simpler than a domain-decomposed MPI: no halo exchange, no particle migration between domains. Particle storage is rank-local for tasks that create particles through the injection callbacks (all production tasks), so MPI avoids full-particle-array memory spikes. Tasks that fill `pic_particles` directly from Lua (the `04_VERIFICATION` suite) are not rank-partitioned and are restricted to single-process runs. The tradeoff is that grid memory is not reduced: each process stores the full grid.

### When to use MPI

MPI is useful when the bottleneck is particle push throughput, not memory
OpenMP alone is typically sufficient for moderate particle counts (up to ~100 million) on a single workstation.
Add MPI when the run fills several hours and the node has multiple sockets or you have access to a cluster.

### Build with MPI support

MS-MPI (Windows) or OpenMPI (Linux) must be installed before configuring CMake.

**Windows — install MS-MPI:**
```text
powershell -ExecutionPolicy Bypass -File tools\setup_msmpi.ps1
```

**Linux — install OpenMPI:**
```bash
bash tools/setup_mpi_linux.sh
```

**Windows — configure and build:**
```text
cmake -S . -B build-mpi -DOPENPIC_ENABLE_MPI=ON
cmake --build build-mpi --config Release
```

The executable is generated at:

```text
build-mpi\bin\Release\open-pic_mpi.exe
```

**Linux — configure and build:**
```bash
cmake -S . -B build-mpi \
  -DCMAKE_BUILD_TYPE=Release \
  -DOPENPIC_ENABLE_MPI=ON
cmake --build build-mpi -j
```

The executable is generated at:

```text
build-mpi/bin/Release/open-pic_mpi
```

A build without `-DOPENPIC_ENABLE_MPI=ON` produces the standard `open-pic` executable and has no MPI dependency.

### Running with MPI

Use a production simulation case whose `main.lua` starts the simulation with:

```lua
require("sim_core").run(state)
```

The cases under `sim/tasks/04_VERIFICATION/` use `verification_common` and can only run in single-process mode.


Windows:

```text
mpiexec -n 4 build-mpi\bin\Release\open-pic_mpi.exe -mpi path\to\case\main.lua
```

Linux:

```bash
mpiexec -n 4 ./build-mpi/bin/Release/open-pic_mpi -mpi path/to/case/main.lua
```

Without `-mpi`, the single-process path is used even when the MPI-enabled binary was built.

Windows:
```text
build\bin\Release\open-pic.exe sim\tasks\04_VERIFICATION\UNIFORM_EQUILIBRIUM\main.lua
```

Linux:
```bash
build/bin/Release/open-pic sim/tasks/04_VERIFICATION/UNIFORM_EQUILIBRIUM/main.lua
```

The number of MPI ranks (`-n`) should not exceed the number of physical CPU cores.
Each rank also spawns OpenMP threads, so the total thread count is `ranks × OMP_NUM_THREADS`.
Set `OMP_NUM_THREADS` explicitly to avoid oversubscription.

Windows:
```text
set OMP_NUM_THREADS=4
mpiexec -n 4 build-mpi\bin\Release\open-pic_mpi.exe -mpi path\to\case\main.lua   & rem 16 threads total on a 16-core machine
```

Linux:
```bash
OMP_NUM_THREADS=4 mpiexec -n 4 ./build-mpi/bin/Release/open-pic_mpi -mpi path/to/case/main.lua   # 16 threads total on a 16-core machine
```

### What changes in MPI mode

| Feature | Single-process | MPI |
|---------|---------------|-----|
| Grid | one full copy | full copy on every rank |
| Particles | all on one process | split evenly by index |
| Field computation | all steps | identical on every rank (after allreduce) |
| `save_grid` | every save step | rank 0 only, after density reduction |
| `save_particles` | every save step | **skipped** (not yet implemented) |
| Particle diagnostics | included | **skipped** |
| Background injection | all steps | rank 0 only |
| Lua `proc_idx` | always 0 | MPI rank index |
| Lua `process_num` | always 1 | total rank count |

### How the density reduction works

After each particle push, every rank scatters its particle subset into a local density buffer. Then `MPI_Allreduce` sums the buffers across all ranks — each rank receives the global sum. The fields (B, E, UE, Te) are then computed independently on each rank from this identical density. Because the input is the same, the output is the same, so no field broadcast is needed.

The reduction covers three quantities per grid cell: `NP`, `UP` (ion bulk velocity × density), and `UP_NP` (face-density accumulator used for velocity normalization). All other cell fields are not communicated.

### Regression Testing MPI

MPI regression checks compare saved `*grd*.dat` files from a single-process run and an MPI run. This tool is PowerShell-only (Windows):

```text
powershell -ExecutionPolicy Bypass -File tools\Run-MpiTaskGridChecks.ps1
```

The test harness creates temporary short-run copies of task files and does not modify the original tasks. Passed test directories are deleted automatically; failed test directories are kept for inspection. Use `-KeepPassedArtifacts` when you need to inspect successful outputs. It caps each copy at a few steps by inserting `state.max_time_steps` before `require("sim_core").run(state)`. The cases in `sim/tasks/MPI_Tests/` set `jitter_enabled = false` on every group. Random jitter changes the particle initialization stream when particles are distributed across ranks, so it is not a stable oracle for strict serial-vs-MPI grid-file equality. Jitter physics can still be tested separately, but MPI grid equivalence tests should use deterministic particle placement.

For tests that check physical correctness rather than implementation
equivalence — analytic solutions, conservation checks, and benchmark
models — see the [Verification tasks](#verification-tasks) suite above;
there is no separate verification/validation plan document in this
repository.

### Lua scripts in MPI mode

Existing Lua scripts work without modification. The `print_mpi.print_root` calls already suppress output on non-root ranks. The globals `proc_idx` and `process_num` hold the MPI rank and the rank count.

The boundary-condition callbacks (`on_set_boundary_*`) are called on every rank because the grid is replicated. Since all ranks share the same density after reduction and compute fields identically, the boundary values are the same on every rank.

### Limitations of the current MPI mode

- **Particle diagnostics are not saved** — `save_particles` is disabled. Grid diagnostics (`save_grid`) are complete.
- **PSTD solver** — works in MPI mode (each rank runs the full FFT), but doubles compute work per rank relative to FDTD. Use FDTD for MPI production runs.
- **Grid memory is not reduced** — each rank holds the full grid. Particle memory is distributed by rank.
- **Group particle diagnostics** — cloud and background group grids are correctly reduced and saved by rank 0.

## 15. Troubleshooting

### `opic_trace.log` grows rapidly

This usually means a diagnostic trace is being written for every low-density cell.
Check whether `backgr_fracture` or another threshold function is logging per-cell messages.

### Edge density or velocity is wrong

Check the boundary-condition order and the quantity layout.
`NP` is cell-centered, while `UPx`, `UPy`, and `UPz` are face-centered.
 The denominator used for velocity normalization must match the face location.

### Large `div(E)`

The hybrid model computes `E` from Ohm's law rather than by solving a Poisson equation.
Therefore the diagnostic `div(E)` is not constrained to vanish.

### PSTD time step is very small

PSTD has a different stability condition from FDTD.
Use PSTD as a controlled numerical experiment, and keep FDTD as the reference unless the simulation series is specifically designed to compare field solvers.
