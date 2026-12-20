# OpenPIC

OpenPIC is a 3D hybrid particle-in-cell plasma simulation framework with kinetic ions, fluid electrons, Lua-based problem configuration, and MPI/OpenMP parallel execution.

Ions are represented as kinetic macroparticles. Electrons are modeled as a massless fluid governed by a generalized Ohm's law. Electromagnetic fields are advanced on a staggered Yee C-grid using CGS-Gaussian units.

## Project Status

OpenPIC has been tested on Windows 11 and Ubuntu 26.04 LTS.

OpenPIC is research-oriented scientific software intended for plasma simulation, numerical experimentation, verification studies, and reproducible computational research.

The Windows build using MSVC from Visual Studio 2026 is the primary verified configuration, with MPI support through Microsoft MPI.
The Ubuntu build (GCC, OpenMPI) also works — see [Quick Start (Ubuntu)](#quick-start-ubuntulinux) — but has not been verified as thoroughly as Windows.

## Quick Start

The instructions below cover Windows and Ubuntu/Linux.

## Quick Start (Windows)

Run these commands from a command prompt in which the x64 compiler environment of Visual Studio 2026 is loaded:

```bat
call "C:\Program Files\Microsoft Visual Studio\18\<Edition>\VC\Auxiliary\Build\vcvars64.bat"
```

Replace `<Edition>` with the installed edition (`Community`, `Professional`, `Enterprise` or `Insiders`).

### 1. Clone the Repository

The example cases live in their own repository, mounted here as a submodule, so
clone recursively:

```bat
git clone --recurse-submodules https://github.com/dozzes/open-pic-3.git
cd open-pic-3
```

### 2. Build in Release Mode

```bat
cmake -S . -B build
cmake --build build --config Release -j
```

The executable is generated at:

```text
build\bin\Release\open-pic.exe
```

### 3. Run a Verification Case

Change into the case directory and pass only the file name:

```bat
cd sim\tasks\04_VERIFICATION\UNIFORM_EQUILIBRIUM
..\..\..\..\build\bin\Release\open-pic.exe main.lua
```

The working directory matters. OpenPIC does not change directory on startup, so
the `package.path` line at the top of every case and the `diag/` output
directory are both resolved against wherever the executable was launched from.
Started from the repository root, a case cannot find the shared Lua library.

Diagnostic files are written to the `diag/` directory inside the simulation case directory.

## Quick Start (Ubuntu/Linux)

### 1. Install the Build Tools

```bash
sudo apt update
sudo apt install -y build-essential cmake
```

### 2. Clone the Repository

The example cases live in their own repository, mounted here as a submodule, so
clone recursively:

```bash
git clone --recurse-submodules https://github.com/dozzes/open-pic-3.git
cd open-pic-3
```

### 3. Build in Release Mode

```bash
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build -j
```

The executable is generated at:

```text
build/bin/Release/open-pic
```

### 4. Run a Verification Case

Change into the case directory and pass only the file name:

```bash
cd sim/tasks/04_VERIFICATION/UNIFORM_EQUILIBRIUM
../../../../build/bin/Release/open-pic main.lua
```

The working directory matters. OpenPIC does not change directory on startup, so
the `package.path` line at the top of every case and the `diag/` output
directory are both resolved against wherever the executable was launched from.
Started from the repository root, a case cannot find the shared Lua library.

## Build with MPI Support

### Windows

Install Microsoft MPI:

```bat
powershell -ExecutionPolicy Bypass -File tools\setup_msmpi.ps1
```

Configure and build:

```bat
cmake -S . -B build-mpi -DOPENPIC_ENABLE_MPI=ON
cmake --build build-mpi --config Release -j
```

The executable is generated at:

```text
build-mpi\bin\Release\open-pic_mpi.exe
```

### Ubuntu/Linux

Install OpenMPI:

```bash
sudo apt install -y libopenmpi-dev openmpi-bin
```

Configure and build:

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

For MPI execution options and recommended OpenMP settings, see
[Running with MPI](docs/OpenPIC_User_Guide.md#running-with-mpi) in the User Guide.

## Key Features

* Three-dimensional hybrid particle-in-cell simulation
* Kinetic ion macroparticles
* Massless fluid-electron model
* Generalized Ohm's law
* Staggered Yee C-grid
* FDTD and PSTD field solvers
* Lua-based simulation configuration through one `state` table, checked against a schema before the run
* Checkpoint and resume (`-stop-at`, `-stop-after`, `-resume`) for long runs
* MPI distributed-memory parallelism
* OpenMP shared-memory parallelism
* Diagnostic output for particles and grid quantities
* Verification and regression-test workflows
* Separation of the numerical core from problem-specific simulation setup

## Physics Model

OpenPIC separates the computational core from problem definitions.

The numerical core is implemented in C++ and provides:

* particle initialization and particle pushing;
* charge and current deposition;
* electromagnetic-field solvers;
* particle-to-grid and grid-to-particle interpolation;
* boundary-condition infrastructure;
* diagnostic output;
* Lua bindings;
* MPI and OpenMP execution support.

Simulation scenarios are defined through Lua scripts. Geometry, initial conditions, boundary conditions, plasma parameters, particle populations, numerical methods, and diagnostic settings can therefore be changed without modifying the C++ core.

See [docs/OpenPIC_User_Guide.md](docs/OpenPIC_User_Guide.md) for the complete configuration reference.

One example problem supported by this architecture is the expansion of a plasma cloud into a magnetized background plasma in the transition between magnetolaminar and gas-dynamic regimes.

This problem can be characterized by two dimensionless parameters:

* **M_A = V_cloud / V_A** — Alfvén Mach number
* **Δ = (R_g / R_L)²** — magnetolaminar parameter

where:

* `V_cloud` is the characteristic cloud expansion velocity;
* `V_A` is the Alfvén velocity of the background plasma;
* `R_g` is the characteristic cloud radius;
* `R_L` is the characteristic ion Larmor radius.

The limiting regimes are:

* **Δ >> 1** — electromagnetic braking dominates;
* **Δ << 1** — gas-dynamic behavior dominates.

## Clone

```text
git clone https://github.com/dozzes/open-pic-3.git
cd open-pic-3
```

## Build

### Requirements

* CMake 3.13 or later

Windows:

* Microsoft Visual Studio 2026 with MSVC (x64)
* Microsoft MPI for MPI-enabled builds
* Run all commands after `call "C:\Program Files\Microsoft Visual Studio\18\<Edition>\VC\Auxiliary\Build\vcvars64.bat"`

Ubuntu/Linux:

* `build-essential` and `cmake` (`sudo apt install -y build-essential cmake`)
* `libopenmpi-dev` and `openmpi-bin` for MPI-enabled builds
* Run all commands from a regular terminal; see [Quick Start (Ubuntu)](#quick-start-ubuntulinux) for the full sequence

Optional, both platforms:

* 7-Zip (`7z` on PATH). When a case saves the whole grid, each save step is packed into `<step>.7z`, which is 8 to 18 times smaller than the raw dumps on the cases measured. Without 7-Zip the run prints one note and keeps the dumps unpacked; the verification report and the benchmark runner read them either way.

### Standard Build

Windows:

```bat
cmake -S . -B build
cmake --build build --config Release -j
```

The executable is generated at:

```text
build\bin\Release\open-pic.exe
```

Ubuntu/Linux:

```bash
sudo apt update
sudo apt install -y build-essential cmake
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build -j
```

The executable is generated at:

```text
build/bin/Release/open-pic
```

### Build with MPI Support

### Windows

Install Microsoft MPI:

```bat
powershell -ExecutionPolicy Bypass -File tools\setup_msmpi.ps1
```

Configure and build OpenPIC with MPI enabled:

```bat
cmake -S . -B build-mpi -DOPENPIC_ENABLE_MPI=ON
cmake --build build-mpi --config Release -j
```

The executable is generated at:

```text
build-mpi\bin\Release\open-pic_mpi.exe
```

### Ubuntu/Linux

Install OpenMPI:

```bash
sudo apt install -y libopenmpi-dev openmpi-bin
```

Configure and build OpenPIC with MPI enabled:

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

For MPI execution options and recommended OpenMP settings, see
[Running with MPI](docs/OpenPIC_User_Guide.md#running-with-mpi) in the User Guide.


## Run

Run the uniform-equilibrium verification case from its own directory.

Windows:

```bat
cd sim\tasks\04_VERIFICATION\UNIFORM_EQUILIBRIUM
..\..\..\..\build\bin\Release\open-pic.exe main.lua
```

Ubuntu/Linux:

```bash
cd sim/tasks/04_VERIFICATION/UNIFORM_EQUILIBRIUM
../../../../build/bin/Release/open-pic main.lua
```

Both the Lua path and the relative entries in `package.path` are resolved
against the current directory, not the repository root, and the executable does
not change directory on startup. Launching a case from anywhere other than its
own directory leaves `require` unable to find the shared Lua library.

### MPI Execution

The following example starts four MPI ranks with four OpenMP threads per rank.
Run it from the case directory, for the same reason.

Windows:

```bat
cd sim\tasks\04_VERIFICATION\UNIFORM_EQUILIBRIUM
set OMP_NUM_THREADS=4
mpiexec -n 4 ..\..\..\..\build-mpi\bin\Release\open-pic_mpi.exe -mpi main.lua
```

Ubuntu/Linux:

```bash
cd sim/tasks/04_VERIFICATION/UNIFORM_EQUILIBRIUM
OMP_NUM_THREADS=4 mpiexec -n 4 ../../../../build-mpi/bin/Release/open-pic_mpi -mpi main.lua
```

A successful run creates diagnostic output under the simulation run directory.

Diagnostics are written to the `diag/` directory as tab-separated `.dat` text files. Depending on the selected diagnostics, each row represents a grid node, particle, time sample, or other simulation quantity.

See [Diagnostics](docs/OpenPIC_User_Guide.md#11-diagnostics) in the User Guide for file formats and column definitions.

## Configuration

Simulations are configured through a Lua entry file, normally named `main.lua`.
There are two workflows:

* **Production cases** (the example cases below) build one `state` table with
  the field, the electron model and a list of particle groups, and pass it to
  `require("sim_core").run(state)`. The schema rejects unknown keys and
  inconsistent combinations before the first step; `open-pic -check-input
  main.lua` runs only this check.
* **Verification cases** call `verify.run{...}` from
  `sim/tasks/04_VERIFICATION/lib/verification_common.lua`, which fixes the
  grid, the background and the diagnostics of a reference problem.

The Lua configuration controls:

* grid dimensions and spacing;
* simulation time step;
* number of time steps;
* background plasma density;
* background electromagnetic fields;
* particle-group initialization;
* particle and field boundary conditions;
* FDTD or PSTD solver selection;
* diagnostic frequency and output selection.

Minimal verification example from:

`sim/tasks/04_VERIFICATION/UNIFORM_EQUILIBRIUM/main.lua`

```lua
local verify = require("verification_common")

verify.run({
    case_name = "UNIFORM_EQUILIBRIUM",
    nodes = 17,
    h = 1.0,
    Bz0 = 1.0,
    backgr_dens = 1.0,
    time_steps = 4,
    save_time_steps = 1,
    save_whole_grid = true,
})
```

A production case is shown in full in
[Lua Configuration](docs/OpenPIC_User_Guide.md#6-lua-configuration) of the User
Guide, together with the parameter reference.

## Verification and Testing

OpenPIC includes C++ tests, simulation-level verification cases, and regression-testing workflows.

The verification suite is intended to detect errors in:

* particle motion;
* field advancement;
* particle-grid coupling;
* equilibrium preservation;
* boundary-condition handling;
* MPI execution;
* diagnostic output;
* changes in numerical results between revisions.

Available verification and benchmark scenarios are located under:

```text
sim/tasks/04_VERIFICATION/
```

One script builds OpenPIC in Release, builds the C++ test suite and runs it:

```text
tools\build_and_test.cmd     (Windows: loads vcvars64.bat itself if needed)
tools/build_and_test.sh      (Linux)
```

The same steps by hand (same commands on Windows and Linux):

```text
cmake -S . -B build-tests -DOPENPIC_BUILD_TESTS=ON
cmake --build build-tests --config Release --target openpic_tests
ctest --test-dir build-tests -C Release --output-on-failure
```

Ten of the 11 verification cases run through one script (Windows, after
`tools\build_and_test.cmd`). With `-KeepArtifacts` each run stays next to its
case as `VV_<case>_<stamp>`; the script ends with a Summary table:

```text
powershell -NoProfile -ExecutionPolicy Bypass -File tools\Run-VerificationBenchmarks.ps1 -KeepArtifacts
```

The whole set takes about 8 minutes; the two magnetosonic cases take the
longest (about 2 and 3 minutes). The runner prints the cases with their
expected times first and the case number and the time left before each case.
It checks every case against its criterion: the uniform-equilibrium and div B
cases itself, the inflow case through `tools/verify_inflow_density.py`, and the
magnetosonic and whistler cases through the report script below, run on that
one case. It therefore needs the report's Python packages.
At the end the runner adds the report pages of the other cases, so the HTML
report of the set, with a description of each case, its criterion, the
PASS/FAIL verdict, plots and animations, lists all 10 cases in
`sim\tasks\04_VERIFICATION\VV_report_<stamp>\index.html`
(needs Python with numpy, scipy, pandas, matplotlib and Pillow, and `7z` in PATH
if the runs packed their dumps). The command below builds it again from the
run directories, which the runner keeps only with `-KeepArtifacts`:

```text
python tools\make_verification_report.py sim\tasks\04_VERIFICATION
```

`ION_BEAM_UNSTABLE` takes about 8 minutes, as long as the rest of the set, so
the runner leaves it out. Run it by hand from its directory and add it to the
report with `--extra`:

```text
cd /d sim\tasks\04_VERIFICATION\ION_BEAM_UNSTABLE
..\..\..\..\build\bin\Release\open-pic.exe main.lua
cd /d ..\..\..\..
python tools\make_verification_report.py sim\tasks\04_VERIFICATION --extra ion-beam-unstable=sim\tasks\04_VERIFICATION\ION_BEAM_UNSTABLE
```

See:

* [Build and run C++ verification tests](docs/OpenPIC_User_Guide.md#build-and-run-c-verification-tests)
* [Regression testing](docs/OpenPIC_User_Guide.md#regression-testing)

for the complete verification and regression-checking workflow.

| Case | Directory | What it checks |
| --- | --- | --- |
| Uniform equilibrium (CIC) | `UNIFORM_EQUILIBRIUM` | A spatially uniform background plasma stays uniform: no spurious force from particle push, deposition, or field solve (default CIC particle shape) |
| Uniform equilibrium (NGP) | `UNIFORM_EQUILIBRIUM_NGP` | Same equilibrium check with nearest-grid-point deposition |
| Uniform equilibrium (TSC) | `UNIFORM_EQUILIBRIUM_TSC` | Same equilibrium check with triangular-shaped-cloud deposition |
| Linear magnetosonic wave | `LINEAR_MAGNETOSONIC` | Perpendicular fast wave: fitted ω within 0.5 % of the Standard scheme's discrete frequency ω_d (3.5 % below k·V_A at 16 cells per wavelength), so the scheme error cannot grow |
| Linear magnetosonic wave, Pair2 | `LINEAR_MAGNETOSONIC_PAIR2` | The same wave with the Pair2 Ohm law: fitted ω within 0.5 % of the discrete frequency of Pair2 with its quadratic particle shape (2.4 % below k·V_A at 16 cells per wavelength) |
| Field-loop advection | `FIELD_LOOP_DIVB` | div(B) = 0 preservation under the FDTD curl update while a magnetic field loop advects through the box: max \|div B\| ≤ 10⁻³ |
| Orszag-Tang pattern | `ORSZAG_TANG_2D` | div(B) = 0 preservation for a small-amplitude Orszag-Tang-type field and flow (linear, not the nonlinear vortex): max \|div B\| ≤ 10⁻³ |
| Whistler dispersion (coarse) | `WHISTLER_DISPERSION/COARSE` | Whistler and ion-cyclotron frequencies at k·d_i = 0.5 and h = 2·d_i within 0.1 % of the Standard scheme's discrete frequencies (the cold-plasma formula with k → (2/h)·sin(kh/2)), so the scheme error cannot grow |
| Whistler dispersion (fine) | `WHISTLER_DISPERSION/FINE` | Same comparison at h = d_i, plus second-order convergence to the cold-plasma formula against COARSE |
| Inflow density conservation | `INFLOW_DENSITY_CONSERVATION` | Background density stays constant under continuous inflow/outflow particle injection: density at the box centre within 2 % of the background |
| Ion/ion beam instability | `ION_BEAM_UNSTABLE` | Growth of the cold ion/ion beam instability (V_b = 10 V_A, beam fraction 0.05) on the last wavelength of a box open along the beam: growth rate within 5 % of γ = 0.298 Ω_ci of the linear initial-value solution with the same seed. Run by hand (about 8 minutes), not by the runner |

The `main.lua` header of each case gives its derivation and the measured
numbers behind its criterion. No benchmark output is stored in the repository;
the report is built from the runs of the current build.

## Example Cases

The verification cases above check that the code is correct; the example cases
show what it is for. Thirteen of them, in
[openpic-examples](https://github.com/dozzes/openpic-examples), model the
expansion of a plasma cloud into a magnetized background plasma, varying the
Alfvén Mach number, the shape of the background field, and the speed of the
background flow.

They are mounted here as a submodule. A recursive clone brings them in; an
existing clone picks them up with:

```text
git submodule update --init --recursive
```

The cases then sit under `sim/tasks/examples/` and run the same way as a
verification case — from the case directory:

```bat
cd sim\tasks\examples\01_BASELINE\MA2_D44_UNIF_COLD_LOWRES
..\..\..\..\..\build\bin\Release\open-pic.exe main.lua
```

`MA2_D44_UNIF_COLD_LOWRES` is the one to start with: it is deliberately coarse
and short. The rest are production-sized and take hours. See the
[examples README](https://github.com/dozzes/openpic-examples#the-cases) for what
each case varies.

## Repository Layout

```text
src/                  C++ source files and headers
tests/                Lightweight C++ verification test executable (openpic_tests)
sim/
  lib/                Shared Lua simulation library
                      (simulation core, callbacks, boundary conditions)
  tasks/
    04_VERIFICATION/  Verification and benchmark cases
    MPI_Tests/        Cases used to check MPI runs against single-rank runs
    examples/         Plasma-cloud expansion examples (submodule:
                      github.com/dozzes/openpic-examples)
docs/
  OpenPIC_User_Guide.md
                      Complete user guide
tools/                Setup scripts and diagnostic utilities
3rdparty/             Vendored third-party libraries
                      (Lua, sol2, fmt, pocketfft)
```

## Third-Party Dependencies

| Library                                            | Version | Purpose                                    |
| -------------------------------------------------- | ------: | ------------------------------------------ |
| [Lua](https://www.lua.org/)                        |   5.4.8 | Simulation configuration and scripting     |
| [sol2](https://github.com/ThePhD/sol2)             |   3.3.0 | C++ and Lua bindings                       |
| [fmt](https://github.com/fmtlib/fmt)               |  10.2.1 | String formatting                          |
| [pocketfft](https://github.com/mreineck/pocketfft) |       — | FFT implementation used by the PSTD solver |

## Documentation

* [OpenPIC User Guide](docs/OpenPIC_User_Guide.md) — build instructions, Lua configuration, boundary conditions, MPI execution, diagnostics, testing, and troubleshooting
* [Shared Lua Library Reference](sim/lib/README.md) — reusable Lua simulation components and APIs

Two companion repositories sit alongside this one:

* [openpic-examples](https://github.com/dozzes/openpic-examples) — the example
  cases, mounted here as a submodule at `sim/tasks/examples`
* [openpic-docs](https://github.com/dozzes/openpic-docs) — the research archive:
  analysis notes, article drafts, and the reasoning behind published results.
  It is a record of investigations rather than user documentation, and some of
  its conclusions were later withdrawn

## Citation

> **3D modeling of the plasma expansion in a dipole magnetic field.**  
> *Proceedings of the XXX International Conference on Phenomena in Ionized Gases (ICPIG 2011)*, Belfast, Northern Ireland, UK, August 2011.

## Authors and Acknowledgments

OpenPIC was developed at the Institute of Radiophysics and Electronics of the National Academy of Sciences of Armenia.

Lead developer:

* David Osipyan

## License

OpenPIC is distributed under the terms of the [BSD 3-Clause License](LICENSE).
