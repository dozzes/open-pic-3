# Upstream sync

`open-pic-3` is the release repository. Development happens in `open-pic-2`,
which was squashed into this repository once and shares no history with it, so
changes are not merged — they are ported path by path and verified by tree hash.

## Current baseline

| | |
|---|---|
| Upstream | `https://github.com/dozzes/open-pic-2.git` |
| Synced to | `open-pic-2` `main` `71023f39` (2026-12-14): the `src/core` readability cleanup, verified bit-exact upstream (12 of 12 variants of `tools/refactor_bitexact/deck.lua`, 40 steps) |
| `src/` | byte-identical to upstream; the GCC 15 fixes are now upstream, so no patch step |
| `tests/openpic_tests.cpp`, `tests/fixtures/` | byte-identical to upstream; upstream's research test targets are not carried |
| `sim/lib/groups/*.lua`, flat `sim/lib/*.lua` | byte-identical to upstream |
| `sim/tasks/04_VERIFICATION/` | byte-identical to upstream |
| `sim/tasks/MPI_Tests/*/main.lua` | upstream case body under this repository's header comment |

The second 2026-12-14 pass applied `git diff c88637a1 71023f39 -- src` (40 files, no file added or removed); `src/` tree hash `4859c391` matches upstream. The first 2026-12-14 pass applied `git diff c887cc95 c88637a1` for `src`, `tests/openpic_tests.cpp` and three `sim/lib/groups/*.lua` files; `src/` tree hash `d8391ffc` matches upstream. The baseline before it was `c887cc95` (2026-12-11); before that `46ecb1f` (2026-08-12). The 2026-12 pass took the
whole upstream tree of the paths above rather than individual commits: the
groups schema, the resistive and thermal closures, the paired Ohm operators,
checkpoint/resume, the split of `sim_loop.cpp` into stage modules, and the new
output naming. `sim/lib/tests/test_bound_cond.lua` was deleted upstream
(`3806f848`) and is removed here as well.

## How to port the next batch

```sh
git remote add op2 https://github.com/dozzes/open-pic-2.git   # once
git fetch op2
git switch -c sync/op2-<topic>

# What actually changed in the paths this repository carries:
git log --oneline <baseline>..op2/main -- src tests CMakeLists.txt
git log --oneline <baseline>..op2/main -- sim/lib

# Guard: identical trees mean the upstream diff applies verbatim.
git rev-parse HEAD:src <baseline>:src     # must print the same hash twice

git diff <sha>^ <sha> -- src tests | git apply
```

`CMakeLists.txt` is never taken wholesale — hand-merge it (see the delta table).
Verify each step by tree hash rather than by reading the diff:

```sh
git rev-parse HEAD:src   # compare against: git rev-parse op2/main:src
```

## What must not be ported

- **Research content.** Upstream's `sim/tasks/*` case families, its analysis
  scripts and its `docs/` tree stay in the development repository. This
  repository carries the 18 regression cases (`04_VERIFICATION` ×13,
  `MPI_Tests` ×5) and nothing else; example cases live in the
  `openpic-examples` submodule.
- **Upstream's `.gitmodules`.** It has two gitlinks of its own. This repository
  has exactly one, `sim/tasks/examples`; `3rdparty/` stays vendored so a plain
  `git clone` builds.
- A full `git merge --allow-unrelated-histories` would drag in both of the
  above. Do not use it.

## Deltas this repository owns

Anything below is absent upstream and gets silently reverted by a wholesale
copy. `3994922` once did exactly that to the GCC 15 fixes; since 2026-12-11
those fixes live upstream too.

| File | Delta |
|---|---|
| `CMakeLists.txt` | generated from upstream: the research options (`OPENPIC_BUILD_PAIR2_*`, `OPENPIC_BUILD_MODEL_AUDIT_PROBE`, `OPENPIC_BUILD_Q4_OHM_REPLAY`) and their test targets removed; MPI `OUTPUT_NAME "${PROJECT_NAME}_mpi"`; English comments |
| `3rdparty/lua-5.4.8/CMakeLists.txt`, `3rdparty/sol2-3.3.0/include/sol/optional_implementation.hpp` | GCC 15 fixes with no upstream counterpart — never overwrite |
| `tools/Run-MpiTaskGridChecks.ps1` | upstream script with the executable `build-mpi\bin\Release\open-pic_mpi.exe`; caps each copy through `state.max_time_steps` |
| `tools/Run-VerificationBenchmarks.ps1` | case manifest lists the 10 `04_VERIFICATION` cases this repository ships and copies each verbatim (no shortening); unpacks archived grid dumps through `Expand-OpenPicGridDumps`; checks the inflow case through `tools/verify_inflow_density.py` and the magnetosonic and whistler cases through `tools/make_verification_report.py` run on one case; prints the expected and remaining time |
| `tools/lib/OpenPicTools.ps1` | upstream copy, except that `Expand-OpenPicGridDumps` restores only the whole-grid dump of the latest step, the one `Measure-GridMetrics.ps1` reads |
| `sim/lib/README.md`, `sim/lib/groups/README.md` | upstream text without references to case families, notes and measurement scripts that exist only in the development repository |
| `sim/tasks/MPI_Tests/` | five cases with no upstream directory counterpart; each is an upstream case shortened for serial-vs-MPI grid checks |
| `README.md`, `docs/`, `CONTRIBUTING.md`, `CITATION.cff` | release documentation |

## Repository roles

| Repository | Role |
|---|---|
| `open-pic-2` | development |
| `open-pic-3` | release — this one |
| `openpic-examples` | example cases, mounted here at `sim/tasks/examples` |
| `openpic-docs` | research archive: work logs, article drafts, preprints. Not release documentation — the user guide lives in `docs/` here |
