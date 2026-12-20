# Upstream sync

`open-pic-3` is the release repository. Development happens in `open-pic-2`,
which was squashed into this repository once and shares no history with it, so
changes are not merged — they are ported path by path and verified by tree hash.

Since 2026-12-19 the release is no longer a copy of upstream in the carried
paths. It has removed the AdjointA2 Ohm law and the experimental Pair variants
(`ccb3f92`), and its verification tools differ from upstream (`31fc72d`). The
AdjointA2 removal exists only here. The verification suite itself came from
`open-pic-2` branch `feature/verification-suite` and was fast-forwarded into
upstream `main` on 2026-12-19; the report changes of `31fc72d` followed in
`7ac8f6e5`, its runner changes in `d6c764b4` and `7f10f72f`, the non-finite
check of `Measure-GridMetrics.ps1` in `2a48c8af`, the copying of only the
files git keeps in a case directory in `06df52fb`, the index of every case of
the set in `6a9b4937`. The `numpy` reading of the
inflow script exists only here, and upstream's runner adds three smoke runs
the release does not carry. A port
that copies upstream files or
applies an upstream diff blindly undoes both; the procedure below keeps them.

## Current baseline

| | |
|---|---|
| Upstream | `https://github.com/dozzes/open-pic-2.git` |
| Synced to | `open-pic-2` `main` `6a9b4937` (2026-12-19). Upstream `src/` tree: `4859c39166ad2a47d446efdca52f4ee7b11ff590`, unchanged since `71023f39` (2026-12-14, the `src/core` readability cleanup, verified bit-exact upstream: 12 of 12 variants of `tools/refactor_bitexact/deck.lua`, 40 steps) |
| Verification suite | upstream `main` since the fast-forward to `095355bf`; `9d63304c` adds the runner's reading of `inf`/`nan` grid values and the `build\` binary first, both already in this repository (`7a1c282`, `31fc72d`); `7ac8f6e5` takes the report changes of `31fc72d` upstream; `1f87aa06` the `OpenPicTools.ps1` changes of `31fc72d` and `8a4f0cd9`; `d6c764b4` and `7f10f72f` the runner of `31fc72d` and `b0702cc5`; `79c3c06e` the measurement of `ION_BEAM_UNSTABLE`, carried here in `cf065131`; `2a48c8af` the non-finite check of `Measure-GridMetrics.ps1` of `7a1c282`; `06df52fb` the runner's copying of only the files git keeps, of `c6fc84c6`; `6a9b4937` the report index of every case of the set, of `0ff090c3` |
| Release `src/` tree | `4d86a8264d5ac3145d4b8dbd09299c71b755875a` (after `ccb3f92`; `31fc72d` does not touch `src/`) |

State of each carried path against upstream `6a9b4937`:

| Path | State |
|---|---|
| `src/` | upstream minus the AdjointA2 removal: 13 files changed and 6 deleted, listed in [Removal of AdjointA2](#removal-of-adjointa2-and-the-experimental-pair-variants-ccb3f92). Everything else is byte-identical. The GCC 15 fixes are upstream, so no patch step |
| `tests/openpic_tests.cpp` | upstream minus the AdjointA2 and Pair4 tests, plus `removed_ohm_laws_are_refused` (`ccb3f92`) |
| `tests/fixtures/` | upstream subset: `hybrid_vpic_input_check.lua` and `standard_hotspot_q55.json` belong to research tests and are not carried. Upstream's research test targets are not carried either |
| `sim/lib/groups/physics.lua`, `params_log.lua`, `sim_core.lua` | upstream minus the AdjointA2 removal (`ccb3f92`) |
| `sim/lib/groups/state_schema.lua` | upstream minus the AdjointA2 removal (`ccb3f92`) |
| `sim/lib/groups/diag.lua`, `sim/lib/utils.lua`, `sim/lib/verification_diag.lua` | byte-identical to upstream |
| other flat `sim/lib/*.lua` | byte-identical to upstream; `hybrid_vpic_input.lua` and `q4_fixed_background_lattice.lua` are research libraries and are not carried |
| `sim/tasks/04_VERIFICATION/` | upstream; every file is byte-identical except the header of `ION_BEAM_UNSTABLE/main.lua`; see [Verification suite](#verification-suite-31fc72d) |
| `tools/make_verification_report.py`, `tools/verify_inflow_density.py`, `tools/Run-VerificationBenchmarks.ps1` | upstream with the release deltas listed in [Verification suite](#verification-suite-31fc72d) |
| `tools/lib/OpenPicTools.ps1`, `tools/Measure-GridMetrics.ps1` | byte-identical to upstream |
| `sim/tasks/MPI_Tests/*/main.lua` | upstream case body under this repository's header comment |

The 2026-12-14 passes applied `git diff c887cc95 c88637a1` (for `src`,
`tests/openpic_tests.cpp` and three `sim/lib/groups/*.lua` files) and then
`git diff c88637a1 71023f39 -- src` (40 files, no file added or removed); after
each, the `src/` tree hash matched upstream. The baseline before them was
`c887cc95` (2026-12-11); before that `46ecb1f` (2026-08-12). On 2026-12-19 the
baseline moved from `71023f39` to `7ac8f6e5` without a port: the `src/` tree is
the same, and what `095355bf`, `9d63304c` and `7ac8f6e5` brought into upstream
`main` was already here from `31fc72d` and `7a1c282`. Later that day it moved
to `7f10f72f`, again without a port and with the same `src/` tree: the
upstream commits since `7ac8f6e5` took the release's `OpenPicTools.ps1` and
runner, and the `ION_BEAM_UNSTABLE` measurement of `79c3c06e` came here in
`cf065131`. It then moved to `2a48c8af`, which only adds the non-finite
check of `Measure-GridMetrics.ps1` that the release has had since `7a1c282`,
and then to `06df52fb`, which only adds the runner's copying of only the files
git keeps, made in both repositories at once (`c6fc84c6` here), and then to
`6a9b4937`, which only adds the report index of every case of the set, again
made in both at once (`0ff090c3` here).
The 2026-12 pass
took the whole upstream tree of the carried paths rather than individual
commits: the groups schema, the resistive and thermal closures, the paired Ohm
operators, checkpoint/resume, the split of `sim_loop.cpp` into stage modules,
and the new output naming. `sim/lib/tests/test_bound_cond.lua` was deleted
upstream (`3806f848`) and is removed here as well.

## How to port the next batch

The upstream commit has to be on GitHub first: this repository reads
`open-pic-2` only through the `op2` remote.

```sh
git remote add op2 https://github.com/dozzes/open-pic-2.git   # once
git fetch op2
git switch -c sync/op2-<topic>

# 1. Guard: the release tree is the one recorded above, and the port starts
#    from the recorded upstream baseline. If either hash differs, update the
#    tables in this file first.
git rev-parse HEAD:src           # must print 4d86a826...
git rev-parse <baseline>:src     # must print 4859c391... for <baseline> = 6a9b4937

# 2. What changed upstream in the carried paths.
git diff --stat <baseline> <new> -- src tests/openpic_tests.cpp tests/fixtures \
    sim/lib sim/tasks/04_VERIFICATION CMakeLists.txt \
    tools/make_verification_report.py tools/verify_inflow_density.py \
    tools/Run-VerificationBenchmarks.ps1 tools/lib/OpenPicTools.ps1 \
    tools/Measure-GridMetrics.ps1

# 3. Apply the engine part as a three-way merge, leaving out the files the
#    release deleted. Never copy upstream files over release files.
git diff <baseline> <new> -- src tests/openpic_tests.cpp 'sim/lib/groups/*.lua' \
    ':(exclude)src/core/compatible_hall_curl.*' \
    ':(exclude)src/core/hall_spectral_correction.*' \
    ':(exclude)src/core/pair10_ohm.*' \
  | git apply --3way
```

Resolving conflicts in step 3:

- A hunk that touches AdjointA2, Pair4, HallQ, Compatible10 or one of the
  removed fields ([table below](#removal-of-adjointa2-and-the-experimental-pair-variants-ccb3f92))
  is resolved in favour of the release: the removed code stays removed. The
  part of the same hunk that changes Standard or Pair2 is kept.
- An upstream change that only makes sense with a removed mode (a new
  AdjointA2 option, a Pair4 test) is not ported.
- If upstream changes the checkpoint format, the release format number is
  set by hand: the release is at 5 because its `SolverWorkspace` has no
  AdjointA2 or Pair4 buffers, while upstream `6a9b4937` writes 4.
- Changes to `sim/tasks/04_VERIFICATION/` and the verification tools are
  not in step 3; they are ported by hand from the same upstream diff, as
  described in [Verification suite](#verification-suite-31fc72d).

`CMakeLists.txt` is never taken wholesale: hand-merge it (see the delta table)
and keep the three deleted sources out of the source list.

The `src/` tree no longer matches upstream, so the tree-hash check is
replaced by checks that the release differences survived:

```sh
# Only the AdjointA2 removal may separate the release from upstream: the
# 6 deleted files and changes inside the 13 changed ones, nothing more.
git diff --name-status <new> HEAD -- src

# The removed sources stay removed.
git ls-files 'src/core/compatible_hall_curl.*' 'src/core/hall_spectral_correction.*' \
    'src/core/pair10_ohm.*'                                # must print nothing

# The refusal test is still there (and passes under ctest).
git grep -n removed_ohm_laws_are_refused -- tests/openpic_tests.cpp
```

After the port, build, run `ctest` and the verification runner
(`tools/Run-VerificationBenchmarks.ps1`, 10 cases) and `ION_BEAM_UNSTABLE` by
hand; then record the new
release `src/` tree and the new upstream baseline in the tables above.

## What must not be ported

- **Research content.** Upstream's `sim/tasks/*` case families, its analysis
  scripts and its `docs/` tree stay in the development repository. This
  repository carries the 15 regression cases (`04_VERIFICATION` ×10,
  `MPI_Tests` ×5) and nothing else; example cases live in the
  `openpic-examples` submodule.
- **The removed Ohm modes** and anything that needs them (see below).
- **The verification cases the release dropped** (see below).
- **Upstream's `.gitmodules`.** It has two gitlinks of its own. This repository
  has exactly one, `sim/tasks/examples`; `3rdparty/` stays vendored so a plain
  `git clone` builds.
- A full `git merge --allow-unrelated-histories` would drag in all of the
  above. Do not use it.

## Deltas this repository owns

Anything below is absent upstream and gets silently reverted by a wholesale
copy. `3994922` once did exactly that to the GCC 15 fixes; since 2026-12-11
those fixes live upstream too.

### Removal of AdjointA2 and the experimental Pair variants (`ccb3f92`)

Decision of 2026-12-18: the release keeps two Ohm laws, Standard and Pair
(Pair2). Removed:

| Removed | What it was |
|---|---|
| `OhmLaw.AdjointA2` (value 1) | the adjoint A2 Ohm law |
| `ohm_experimental_interpolation_order` | Pair4 (order 4) and order 10 |
| `ohm_experimental_spectral_correction` | HallQ, the complete-current congruence |
| `ohm_experimental_compatible_curl` | Compatible10 |
| `ohm_spectral_periodic_axes` | periodic axes for the two above |
| `ohm_experimental_density_split` | symmetric density split of AdjointA2 |
| `ohm_edge_interpolation_order`, `ohm_edge_density_split_enabled` | retired names of the two fields above, refused as well |

Kept unchanged: Pair2 arithmetic (`calc_pair2_midpoint`,
`calc_pair2_mass_coupling`), the switch of particles to CompatibleQuadratic
under Pair, and `ohm_pair_axial_isotropy`.

| File | Release delta |
|---|---|
| `src/core/compatible_hall_curl.{cpp,h}`, `src/core/hall_spectral_correction.{cpp,h}`, `src/core/pair10_ohm.{cpp,h}` | deleted |
| `src/core/ohm_edge_adjoint.{cpp,h}` | AdjointA2, Pair4 and order 10 removed; Pair2 code moved over unchanged |
| `src/core/field_solver.{cpp,h}`, `src/core/sim_loop.cpp`, `src/core/electron_pressure_face.h`, `src/core/field_energy_budget.cpp`, `src/core/particle_energy_budget.cpp` | calls into the removed modes removed |
| `src/core/solver_workspace.h`, `src/io/checkpoint.cpp` | three AdjointA2/Pair4 buffers removed; checkpoint format 4 → 5 |
| `src/config/config.{h,cpp}` | removed fields gone; `opic_config.txt` no longer has the line `Ohm exp. interp order` |
| `src/lua/bind_to_lua.cpp` | the Lua table `OhmLaw` is read-only; `OhmLaw.AdjointA2` and any unknown name raise an error |
| `sim/lib/groups/state_schema.lua` | any mention of a removed field is refused, even with a neutral value, and so is `ohm_edge_adjoint_enabled = true` without the pair |
| `sim/lib/groups/physics.lua`, `params_log.lua`, `sim_core.lua` | removed fields gone; the lines `ohm_edge_interpolation_order` and `ohm_edge_density_split_enabled` in `lua_params.txt` and their columns in `energy_budget_field.csv` stay as the constants 2 and 0, because upstream tools read them |
| `tests/openpic_tests.cpp` | AdjointA2 and Pair4 tests removed with their code; `removed_ohm_laws_are_refused` added |
| `CMakeLists.txt` | the three deleted sources removed from the source list |

Verified before the commit: 12 of 12 variants of the removal's bit-exact deck
(Standard and Pair, 40 steps) matched `4a3e02f` step by step and file by file;
only the lines of the removed parameters differ in `lua_params.txt` and
`opic_config.txt`. `ctest` passed.

### Verification suite (`31fc72d`)

The release runs 10 cases from `sim/tasks/04_VERIFICATION/`, each with a
PASS or METRIC_FAIL verdict. The suite was written in `open-pic-2` branch
`feature/verification-suite` and taken here at `095355bf`; upstream `main` has
held it since 2026-12-19. Against upstream it differs in the header of
`ION_BEAM_UNSTABLE` and in the tools below.

| Change | Note |
|---|---|
| `LINEAR_MAGNETOSONIC_PAIR2` added | magnetosonic wave under Pair2, checked against the discrete relation of Pair2 with CompatibleQuadratic particles |
| `LINEAR_MAGNETOSONIC`, `WHISTLER_DISPERSION/{COARSE,FINE}`, `lib/verification_common.lua` | `095355bf` versions, unchanged upstream since |
| `LINEAR_ALFVEN`, `ION_BEAM_RESONANT`, `HYBRID_CONDITION_H_GT_CWPI` | deleted; upstream deleted them too |
| `ION_BEAM_UNSTABLE` | upstream `79c3c06e` case. The earlier shortfall of 15.8 % against linear theory came from the open box: the beam injected fresh at −x resets the mode, so the growth over the whole box falls behind. The case reads the growth on the last wavelength before the fresh beam reaches it and compares it with the linear initial-value solution of the same seed: +1.5 % of γ on the upstream run of 2026-12-17. Its header points to `docs/model/` for the theory and says how to run it by hand (about 8 minutes); the runner leaves it out |

The verification tools differ from upstream `6a9b4937` as follows:

| File | Delta |
|---|---|
| `tools/make_verification_report.py` | the `ion-beam-unstable` handler of upstream `79c3c06e` without its branch for the deleted `ION_BEAM_RESONANT`; the theory files it cites are under `docs/model/`, not `docs/paper/`. Everything else is upstream |
| `tools/verify_inflow_density.py` | reads the dump with `numpy.genfromtxt`, since the upstream `dat_io` module is not carried |
| `tools/Run-VerificationBenchmarks.ps1` | without upstream's three smoke runs of cases outside `04_VERIFICATION` (`01_BASELINE` ×2, `03_DIPOLE`), which this repository does not carry, and so without `-TimeSteps`, the shortening of a copied case and the "time not measured" label; the manifest lists the 10 cases of the runner and copies each verbatim. Everything else is upstream |

No longer deltas, because upstream has them too: the runner's reading of
`inf`/`nan` grid values and its search for the binary in `build\` first
(`9d63304c`); the report's `config_value` reading of `opic_config.txt`, the
node, particle and step counts without `openpic.log`, order 2 when the line
`Ohm exp. interp order` is absent and exit code 1 on FAIL or ERROR
(`7ac8f6e5`); `--stamp` with `--case` was upstream before; the latest-step
dump restore and the empty stdin of `OpenPicTools.ps1` (`1f87aa06`); the
runner's verdict through the report or the inflow script, its progress and time
estimate, cleanup of passed cases and one indented block per case (`d6c764b4`,
`7f10f72f`); the non-finite check of `Measure-GridMetrics.ps1` (`2a48c8af`); the runner's
copying of only the files git keeps in a case directory (`06df52fb`); the
report index of every case of the set, with the runner adding the pages of
the cases it checks itself (`6a9b4937`).

To port a later change of the suite, take `git diff <baseline> <new>` over
`sim/tasks/04_VERIFICATION` and the tools above and apply it by hand,
keeping these deltas.

### Other files

| File | Delta |
|---|---|
| `CMakeLists.txt` | generated from upstream: the research options (`OPENPIC_BUILD_PAIR2_*`, `OPENPIC_BUILD_MODEL_AUDIT_PROBE`, `OPENPIC_BUILD_Q4_OHM_REPLAY`) and their test targets removed; MPI `OUTPUT_NAME "${PROJECT_NAME}_mpi"`; English comments; the AdjointA2 sources removed (above) |
| `3rdparty/lua-5.4.8/CMakeLists.txt`, `3rdparty/sol2-3.3.0/include/sol/optional_implementation.hpp` | GCC 15 fixes with no upstream counterpart — never overwrite |
| `tools/Run-MpiTaskGridChecks.ps1` | upstream script with the executable `build-mpi\bin\Release\open-pic_mpi.exe`; caps each copy through `state.max_time_steps` |
| `sim/lib/README.md`, `sim/lib/groups/README.md` | upstream text without references to case families, notes and measurement scripts that exist only in the development repository, and without the removed Ohm modes |
| `sim/tasks/MPI_Tests/` | five cases with no upstream directory counterpart; each is an upstream case shortened for serial-vs-MPI grid checks |
| `docs/model/ion_beam_dispersion.py`, `ion_beam_dispersion.txt`, `ion_beam_instability_derivation.tex` | upstream `docs/paper/` files of the same names; the derivation without its section on the earlier, wrong derivation and without the name of the deleted case `ION_BEAM_RESONANT` |
| `.gitignore` | release list; ignores `whistler_margin.txt` and `*.7z`, which a case run by hand leaves in its directory (upstream keeps all case output out with an allow-list for `sim/tasks/`) |
| `README.md`, `docs/`, `CONTRIBUTING.md`, `CITATION.cff` | release documentation |

## Repository roles

| Repository | Role |
|---|---|
| `open-pic-2` | development |
| `open-pic-3` | release — this one |
| `openpic-examples` | example cases, mounted here at `sim/tasks/examples` |
| `openpic-docs` | research archive: work logs, article drafts, preprints. Not release documentation — the user guide lives in `docs/` here |
