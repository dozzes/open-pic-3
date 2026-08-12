# Upstream sync

`open-pic-3` is the release repository. Development happens in `open-pic-2`,
which was squashed into this repository once and shares no history with it, so
changes are not merged — they are ported path by path and verified by tree hash.

## Current baseline

| | |
|---|---|
| Upstream | `https://github.com/dozzes/open-pic-2.git` |
| Synced to | `46ecb1f` (2026-08-12) |
| `src/` | byte-identical to upstream **before** the GCC 15 commit below |
| `tests/` | byte-identical to upstream |
| `sim/lib/groups/*.lua` | byte-identical to upstream |
| `sim/tasks/04_VERIFICATION/` | byte-identical to upstream |

Commits ported in this pass: `847d83a`, `96ede67` (engine), `d2e7b10`,
`b2ac1f8`, `383cafb` (Lua core), and the `verification_common.lua` part of
`0e5b34d`.

## How to port the next batch

```sh
git remote add op2 https://github.com/dozzes/open-pic-2.git   # once
git fetch op2
git switch -c sync/op2-<topic>

# What actually changed in the paths this repository carries:
git log --oneline 46ecb1f..op2/main -- src tests CMakeLists.txt
git log --oneline 46ecb1f..op2/main -- sim/lib

# Guard: identical trees mean the upstream diff applies verbatim.
git rev-parse HEAD:src 46ecb1f:src        # must print the same hash twice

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
  repository carries the 19 regression cases (`04_VERIFICATION` ×14,
  `MPI_Tests` ×5) and nothing else; example cases live in the
  `openpic-examples` submodule.
- **Upstream's `.gitmodules`.** It has two gitlinks of its own. This repository
  has exactly one, `sim/tasks/examples`; `3rdparty/` stays vendored so a plain
  `git clone` builds.
- A full `git merge --allow-unrelated-histories` would drag in both of the
  above. Do not use it.

## Deltas this repository owns

Anything below is absent upstream and gets silently reverted by a wholesale
copy. `3994922` already did exactly that to the GCC 15 fixes once.

| File | Delta |
|---|---|
| `CMakeLists.txt` | `OPENPIC_PROFILE_PARTICLE_PHASES` option and its definition guard; MPI `OUTPUT_NAME "${PROJECT_NAME}_mpi"`; English comment where upstream's is Russian |
| `src/lua/use_lua.h` | `result.template get<Ret>()` — GCC 15 rejects the untemplated form |
| `src/particles/particles.h` | `#include <cstdint>` |
| `src/mpi/mpi_runtime.cpp` | `[[maybe_unused]]` on `allreduce_density` and `abort` (unused when MPI is off) |
| `src/lua/bind_to_lua.cpp` | the unused `check_sol_result` helper is deleted (`-Wunused-function`) |
| `3rdparty/lua-5.4.8/CMakeLists.txt`, `3rdparty/sol2-3.3.0/include/sol/optional_implementation.hpp` | GCC 15 fixes with no upstream counterpart — never overwrite |
| `tools/Run-MpiTaskGridChecks.ps1` | points at `open-pic_mpi.exe`; overrides `state.braking_times` / `state.pstd_quick_test_steps` only — per-group settings live inside `state.groups[]` and are left to the case file |
| `tools/Run-VerificationBenchmarks.ps1` | case manifest lists the 13 `04_VERIFICATION` cases this repository ships and copies each verbatim (no shortening) |
| `sim/lib/README.md`, `sim/lib/groups/README.md` | upstream points them at case families and notes that exist only in the development repository |
| `sim/tasks/MPI_Tests/` | five cases with no upstream counterpart; each is an upstream case shortened for serial-vs-MPI grid checks |
| `README.md`, `docs/`, `CONTRIBUTING.md`, `CITATION.cff` | release documentation |

## Repository roles

| Repository | Role |
|---|---|
| `open-pic-2` | development |
| `open-pic-3` | release — this one |
| `openpic-examples` | example cases, mounted here at `sim/tasks/examples` |
| `openpic-docs` | research archive: work logs, article drafts, preprints. Not release documentation — the user guide lives in `docs/` here |
