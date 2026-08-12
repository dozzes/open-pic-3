# `sim/lib/groups/` — role-based particle-group core

The production case pipeline for `sim/tasks/*`. It generalizes the old
hardcoded two-population model — a braking `cloud_*` against a `backgr_*` —
into `state.groups[]`, a list of particle-group configurations, each carrying
a `role` (`"beam"` or `"background"`) instead of a fixed name. Those two roles
are the two kinds of population hybrid modelling deals with: an ambient
background plasma, and beams injected into it. An expanding cloud is a kind of
beam — one whose velocities point outward in every direction rather than along
an axis — so it is `role="beam"` with `geometry="ellipsoid"` and
`motion="radial"`, exactly as a collimated jet is `role="beam"` with
`geometry="cone"` and `motion="directed"`. This already covers several beams +
one background, and a dipole/planetary background (field shape is orthogonal to
particle groups).

The `main.lua`/`sim_core.lua`/`state_compat.lua` global-based pipeline and
the intermediate `main_new.lua`/`sim_core_new.lua`/`*_new.lua` explicit-state
pipeline this was ported from have both been deleted — every real case now
either uses this pipeline, or (for `sim/tasks/04_VERIFICATION`, which builds
its own box directly) the smaller module set kept in `sim/lib/` — see
`sim/lib/README.md`.

## Contract: `state.groups[]`

A group is described on two levels. The top level says **what** the population
is and **how it is sampled**: which ion species it consists of, and how that
species is represented by macroparticles. The nested `config` says **what
physical state** it starts in at `t = 0` — the shape it occupies, its size,
content, speed and density profile.

```lua
state.groups = {
    {
        name           = "cloud",
        role           = "beam",
        mi             = cgs.mp,
        Z              = 1,
        macro_on_step  = 25,
        macro_packing  = "lattice",   -- | "shells"
        jitter_enabled = false,
        config         = {
            geometry      = "ellipsoid",  -- | "cone"
            motion        = "radial",     -- | "directed"
            particles_num = 6.0e18,
            Ma            = 2.0,
            Rx            = 1.8216616,    -- semi-axes in cm, half-sizes
            Ry            = 1.8216616,
            Rz            = 1.8216616,
            -- optional: axis ("z", "-z", ...), cone_tip_ratio,
            -- soft_edge_*, mode_seed_*, center_shift_h
        },
    },
    {
        name           = "backgr",
        role           = "background",
        mi             = cgs.mp,
        Z              = 1,
        macro_on_step  = 4,
        macro_packing  = "lattice",
        jitter_enabled = false,
        config         = {
            geometry = "uniform_lattice",
            density  = 1.0e15,
            flow_Ma  = { x = 0.0, y = 0.0, z = 0.0 },
        },
    },
}
```

`particles_num` and `density` count **physical ions**. Everything describing
the PIC sampling of them says "macro": `macro_on_step` and `macro_packing` are
what a case sets, and `physics.compute` derives `group.macro_dist`,
`group.macro_num`, `group.ni` and `state.total_macro_num` from them. No two
fields differ only by "parts" vs "particles".

The dividing line between the two levels is **not** "read once vs. read every
step" — every field here is read at setup. It is what the field describes. A
`config` field would still mean something in a **continuum** formulation of the
same problem, where there are no particles at all: a sphere of radius `Rx`
holding `particles_num` ions, moving at Mach `Ma` with a softened edge, against
a background of a given `density`, is a statement about the plasma. The
top-level sampling fields mean nothing outside PIC: `macro_packing` chooses
between two ways of filling the *same* sphere with macroparticles (a cubic
lattice or concentric shells), and `jitter_dist` is literally half of
`macro_dist`.

Exactly one `role="background"` group is required; any number of
`role="beam"` groups is supported, **including none**. A case with no beam is a
case driven entirely from its boundary — a wind blowing through the box, past
an obstacle or past nothing — and the background alone states it fully. What
such a case loses is every quantity that belongs to a beam and to no one else:
the braking time, the derived box, the beam Larmor radius the step can be
measured in, and the energy the diagnostics normalize by. Each of those is
reported as an error naming what to state instead, at the point where it is
needed, rather than being replaced by a default that would mean nothing.

Top-level scenario fields (`magnetic_field_alg`, `electrons`, the grid step,
...) live alongside them. See `sim/lib/groups/state_schema.lua` for the full field list
and defaults, and the design plan (referenced from project memory
`sim-lib-groups-design`) for the underlying rationale.

## Which beams there can be

Two independent questions tell one beam from another, and the schema asks them
separately instead of folding both into one name:

| | `motion = "radial"` | `motion = "directed"` |
|---|---|---|
| `geometry = "ellipsoid"` | **point release** — laser target, barium/lithium release, explosion debris; anisotropic when the semi-axes differ | **plasmoid** — a blob carried through the ambient as a body, a CME core |
| `geometry = "cone"` | **nozzle plume** — a release vented into a solid angle | **jet** — `cone_tip_ratio = 1` is the straight beam (plasma gun, ion beam, solar-wind stream); above 1 a flaring stellar or accretion jet, below 1 a converging one |

A single name for both — `"spherical_cloud"`, `"directed_jet"` — leaves whole
families of beam inexpressible: an elongated release, a jet that widens as it
travels, a compact plasmoid moving as a body.
Deliberately still inexpressible, until a case needs one: a hollow shell, a ring
or torus, a slab spanning the box, and continuous injection through a wall — the
last of which is a boundary condition rather than a region, and is already how
the background inflow works.

`config.geometry` names **the region the population occupies** and nothing else:
not the packing inside it, which is `macro_packing` (shells and a cubic lattice
fill the very same sphere), and not where the velocities point, which is
`config.motion`. Placement dispatches on the (geometry, packing) pair, and each
placement reads `motion` itself.

`config.axis` may be signed — `"-x"`, `"-y"`, `"-z"` alongside the bare letters —
which is what lets two beams face each other rather than travel side by side. It
says which way a `"directed"` beam is headed and, for a cone, which way it
flares; the geometry is otherwise identical to that of the unsigned axis. The
sign belongs on the axis and not on a negative `Ma`, which is a Mach number: the
speed is what fixes the beam's braking radii, its initial energy `W0` and the CFL
step, and a negative one would quietly take all three with it.

A beam states its size as three semi-axes `Rx`/`Ry`/`Rz` **in cm**, half-sizes
measured from the center, like every other physical quantity a case declares. A
size in cells would make the physical beam the product of two numbers, so
refining the mesh would silently shrink it and a resolution scan would stop
being one.

## The grid step

Stated by the case in exactly one of three ways:

```lua
state.h_over_RL = 0.1         -- resolve the physics: the cell as a fraction of
                              -- the smallest beam Larmor radius (0.1 is the
                              -- ten-cells-per-radius convention)
state.h_over_di = 0.5         -- the cell in background inertial lengths
state.h         = 2.277077    -- the cell itself, in cm
```

All three name `h` and differ only in the yardstick, so stating two of them is a
contradiction rather than extra detail. A resolution scan varies the step, and
for it the step *is* the independent variable — which is why the third form
exists at all. The first form measures the step against a beam's Larmor radius
and is therefore unavailable to a case with no beam, which states one of the
other two.

None of the three is clamped. A cell below the background inertial length is a
legitimate regime — applicability check #1 calls it the resolving one and holds
it to the whistler CFL — so the library computes the step the case asked for and
reports on it, rather than quietly substituting one of its own.

## The electrons

The electrons are a massless fluid rather than a particle group, so a case names
the closure they are carried with instead of describing them the way it
describes the ion populations:

```lua
state.electrons = "cold"      -- no electron pressure, no resistivity, Te = 0
state.electrons = "thermal"   -- a 1 eV fluid with Spitzer resistivity and the
                              -- electron pressure gradient that goes with it
```

A run always has electrons and always needs a closure for them, so this is a
choice *of* a model rather than the switching on of a feature. Whether the
thermal knobs (`electron_thermal_conductivity`, `Spitzer_*`, `hyper_resistivity`,
`kappa_*`) mean anything at all follows from this one word.

## The density floor

The smallest density a cell is allowed to hold, stated as a fraction of the
background density so that it says the same thing whatever the case's density is:

```lua
state.density_floor = 0.3     -- the default, and what every completed series ran at
```

It is worth stating deliberately rather than inheriting, because it is not only
the guard on the `1/n` divisions of Ohm's law. A cell that reaches the floor is
flagged `floored()`, and the solver zeroes E on that cell's faces, which by
Faraday freezes B there. The floor therefore draws the line between the part of
a rarefied region that is computed and the part that is merely held fixed. In a
flow past a body that line falls in the wake: at 0.3 of the incoming density a
magnetotail, one to two orders more rarefied than the wind, lies entirely
underneath it and comes out as vacuum with a frozen field.

Lowering it is bounded by the `1/n` divisions it guards, which grow without
limit as it falls; raising it is bounded by shot noise, since a background cell
that fluctuates below the floor fractures — applicability check 5 weighs
`3*sigma` against `1 - density_floor` and warns when they meet. Changing it at
all makes a run incomparable with the series that used the default.

## How long the run lasts

A case runs in **two phases**, because the number it needs in order to state its
duration — the braking time `Tt` — is one this library derives:

```lua
local physics = require("physics")
physics.derive_scales(state)          -- h, tau, Tt, V_domain_max, RL, Rb, ...

state.braking_times = 1.5             -- 1.5 braking times of the first beam to brake

require("sim_core").run(state)        -- builds the grid, then runs
```

That one number is the whole statement of the domain. A run whose clock is not a
braking time — a number of cyclotron periods, a wave transit — states seconds
instead, and the two forms are mutually exclusive:

```lua
state.duration = 50.0 / background.Wci
```

A case with no beam has no braking time at all and states seconds necessarily.
Its natural clock is the crossing of the box by the flow, `length_x / v`, since
that is the time after which the box holds none of the plasma it started with.

**The box follows and is not stated.** The plasma that reaches furthest starts
at the edge of a beam and never slows down, so the smallest box the stated
duration can be computed in has

```
half-side = R_max + V_domain_max * duration
```

and that is the box the library builds: a cube, snapped to `h`, with odd node
counts. There is no margin factor to tune, because "how long to compute" then
fixes "how much room to give" — one number, one box, and no way for the two to
disagree.

A case whose statement of the problem **is** a mesh — another code's grid to be
matched, a box deliberately wider than the run needs, a box long in one
direction for a directed flow — overrides that and writes the counts itself:

```lua
state.nodes_x, state.nodes_y, state.nodes_z = 155, 77, 77
```

All three are stated, because the box need not be a cube and two of them cannot
be read off the third. A case with no beam always writes them: the derived box
is the room an expansion needs, and nothing expands there.

Every count is odd, so that the box has the center node the group centers sit
on. A derived count is made odd; a stated even count is an error rather than a
number the library silently increments.

Applicability check #6 (shortest box side / front travel) is a real test only
for a stated mesh. For a derived box it is satisfied by construction, since the
box was built from that same bound; judging one of those needs the *measured*
front rather than the free-streaming estimate. With no beam there is no front to
contain and the check reports `n/a`: the flow is *meant* to cross the box and
leave through the far face.

## The magnetic field block

The ambient magnetic field is declared in a block of its own, for the same
reason the groups are: almost nothing about it is common to all cases.

```lua
state.magnetic_field = { B0 = { x = 0.0, y = 0.0, z = 100.0 } }
state.magnetic_field = { shape = "dipole_pole", B_ref = 100.0, Bratio = 200 }
```

A **uniform** field is stated as the vector it is, in Gauss: its norm is the
magnitude every derived plasma quantity is built from (`V_A0`, `Wci`, `RL`,
`Rb`, and the `E_scale`/`B_scale` normalizations, logged as `B0_abs`), and its
direction is where **B** points. A field across the flow is therefore
`B0 = { x = 100, y = 0, z = 0 }`, and an oblique field is written out component
by component — instead of a scalar whose direction was implied by the shape
name (`"uniform_x"`, `"uniform_tilted"`) plus a separate `B_tilt_deg` angle.

A **dipole** field is not uniform anywhere, so a vector would be a fiction
there. Each dipole shape is built about the *z* axis and states a scalar
`B_ref`, the magnitude at its own reference point (the box center for
`dipole_pole`/`dipole_equator`, the equatorial surface for `planet_dipole` and
`planet_dipole_imf`, the superimposed uniform `Bz` for
`center_magnetic_dipole_field`), plus its own geometry (`Bratio`, `dipole_x`,
`planet_radius_h`, `planet_at_Rt`, `moment`).

```lua
state.magnetic_field = { shape = "planet_dipole_imf", B_ref = 1.85e-3,
                         B0 = { x = 0, y = 0, z = 5.0e-5 },
                         planet_radius_h = 10 }
```

`planet_dipole_imf` is the one shape that states **two** fields, because a body
standing in a wind has two: `B_ref` belongs to the body and fixes how far out
the wind is stopped, while `B0` belongs to the plasma streaming past and is what
every wind scale is built from — `V_A0`, the gyrofrequency, the inertial length,
the Mach number the flow is stated in, the motional **E** the boundary carries.
The older `planet_dipole` has no ambient field, so a case using it necessarily
builds all of those from the planet's own surface field.

**The time step is sized by the strongest field the plasma can reach, not by the
ambient one.** With a body in the box those differ by the ratio of surface to
ambient field — a factor of 74 in the case above — and plasma does reach the
surface, down the cusps. A `tau` chosen from the ambient field leaves
`Wci*tau >> 1` there and the run dies on its first step. `state_schema.peak_field`
answers "the strongest field reachable" per shape; for every shape other than
`planet_dipole_imf` it returns the ambient value, so no previously computed case
changes.

Validation is per shape: a case declares only the fields its own shape uses,
and anything else in the block is unrecognized — which stops the run, like an
unrecognized field at any other level.

Multi-species groups (mixed ion composition within a single group) are
explicitly **out of scope** — one ion species (`mi`/`Z`) per group.

## What a save step writes

Every `state.save_time_steps` steps the engine writes the grid as text. **One
setting says what it writes**, because "a slice", "every level of a direction"
and "the whole box" are three ways of asking for the same volume and only one of
them can be the answer:

```lua
state.grid_output = "z"                    -- the equatorial slice (the default)
state.grid_output = "xz"                   -- two slices
state.grid_output = "z=120"                -- that slice cut at node 120
state.grid_output = "volume"               -- the whole box, one file per step
state.grid_output = { "z=120", "volume" }  -- both
state.grid_output = "none"                 -- no grid output at all
```

Where a slice is cut is part of the slice, not a setting beside it. A bare
direction is cut through the **center of the first beam**, or through the box
center in a case with no beam; `"z=120"` names the level instead, which is how a
case looks at a plane the beam is not in. The engine writes **that level and no
other** — `state.grid_output` is handed to it as a plane switch plus a level
index (`save_grid_z_plain_index` and its two siblings) — so a series of slices
costs a series of slices, with nothing surplus to archive or to delete:
`groups/diag.lua` moves the files into `./diag` and that is the whole save step.
The setup table prints the setting with every level filled in
(`grid output: z=120, volume`), because a run whose slice misses the beam
produces plausible files and no front.

Whatever is written is written for the **total** grid and for **each particle
group** separately (`all_z_*`, `cloud_z_*`, `backgr_z_*`): which population
carries the density a slice shows is a physical question the total cannot
answer.

The volume form is for a case whose result is a shape rather than a plane
through one — a body in a flow, anything to be animated in 3D. It gives one file
per group per save step (`<group>_xyz_grd_<step>.dat`), which is what
`tools/export_volume_tecplot.py` turns into a Tecplot 360 transient zone
sequence. A volume snapshot is hundreds of megabytes that only Tecplot reads, so
these steps are packed into `<step>.zip` — that archive is the one thing
`"volume"` changes about the save step.

Any other output name a case states — a misspelling, or a setting this library
does not have — stops the run before it starts, together with every other
unrecognized field, since a case whose output setting is ignored runs to
completion and produces no front.

## Module map

| Module | Role-based dispatch |
|---|---|
| `state_schema.lua` | validates `state.groups[]` at all three levels (scenario, group identity, `group.config`), including that the grid step is stated exactly one way; a missing required field warns, an unrecognized one raises once with the full list; `group_by_role`/`groups_by_role`/`group_by_name` lookup helpers |
| `physics.lua` | `derive_scales()`: background group defines `V_A0`/`h`/CFL scales, each beam gets its own `RL`/`Rb`/`Rg`/`Tt`/`Delta`, case `Tt` = min over beams (absent with no beam). `build_domain()`: grid, group centers, box center and background particle count, from the box the case stated in between; publishes `state.W_ref`, the energy the diagnostics normalize by — the beams' total `W0`, or with no beam the kinetic energy of one box volume of the incoming flow |
| `init_particles.lua` | `(config.geometry, macro_packing) -> placement_fn` dispatch table (`ellipsoid/lattice`, `ellipsoid/shells`, `cone/lattice`, `uniform_lattice/lattice`); each placement reads `config.motion` itself through a `velocity_at` of its own; the 8-octant mirroring every variant uses to build its lattice fast is an implementation detail, neither a geometry nor a packing; owns the region volume/count/membership helpers, so the volume the density is divided by, the macroparticles reserved, the points placed and the holes the background leaves cannot disagree; owns the geometry counting functions `sim/lib/parts_count.lua` provides for the older `verification_common.lua` consumer instead |
| `init_field.lua` | dipole/planet shapes center on the first beam, or on the box center when there is none; Te fill asks `init_particles.point_in_region` about every beam |
| `diag.lua` | energy normalization = `state.W_ref`; moves the slices `state.grid_output` named into `./diag`, and packs the step into `<step>.zip` only when the case asked for the volume; the front diagnostics in `tools/` run only when there is a beam for them to measure |
| `callbacks.lua` / `bound_cond.lua` | inflow/boundary conditions read the background group found by role, not by name |
| `applicability.lua` | shot-noise check loops over every group |
| `params_log.lua` | loops over `state.groups` instead of printing a fixed cloud/backgr pair |
| `sim_core.lua` | orchestrator: grid build, callbacks, params log, particle placement, field init, in that order (the scale derivation happens earlier, in the case's own `derive_scales()` call) |

`cgs.lua`, `em_field.lua`, `print_mpi.lua`, `utils.lua` are **not**
duplicated — a case using this core puts `groups/` first on `package.path`
so its own modules resolve there, falling through to the shared `lib/`
modules for everything else:

```lua
package.path = package.path .. ";../../../lib/groups/?.lua;../../../lib/?.lua"
require("sim_core").run(state)
```

## Verification

Two cases, both hand/Python cross-checked outside the engine; running either
through the actual engine (`opic main_groups.lua`) is left to the user per the
"no self-build" rule. Both live in the development repository — the paths below
are given for provenance, not as directories of this release.

1. `09_DENSE_CLOUD/MA5_D2_UNIF_COLD_H0P2D_SHORT/main_groups.lua`
   expresses that already-validated 2-group case (cloud=beam,
   backgr=background at rest) through `state.groups[]`. **Actually run through
   the engine** (`open-pic.exe main_groups.lua`) and diffed against
   `lua_params_NEW.txt` in the same directory: `h`, `tau`, `RL`, `R0`,
   `cloud_dens`, `Rb`/`Rg`/`Rt`, `Tb`/`Tg`/`Tt`, `Delta`/`Eps`, `x_nodes`,
   `full_time_steps`, `cloud_parts_num` match to floating-point precision.
   `background parts_num` differs by +13 out of 9,311,412 (9311425 vs
   9311412) — an expected, self-consistent side effect of a bug fix in
   `init_particles.lua` (see below), not a defect.

   This surfaced and fixed a real bug: `place_uniform_lattice` originally
   tested sphere-exclusion once for the base octant point and applied that
   single result to all up to 8 mirrored copies, while
   `count_uniform_minus_spheres` (used to size `pic_particles.size`) tested
   exclusion per mirror — necessary for correctness once multiple,
   possibly off-origin beams exist. The two are only equivalent in
   exact arithmetic; at the sphere boundary, `origin.x + x` vs
   `origin.x + (-x)` can round to different doubles, so the reserved count
   and the actually-placed count could disagree — which crashed as
   `invalid deque<T> subscript` (a C++ `std::out_of_range` from
   `Particles::set`). Fixed by making `place_uniform_lattice` test
   exclusion per mirror via a `place_if_free` helper, matching
   `count_uniform_minus_spheres` exactly. The now-expected +13 particle
   drift on this single-origin-sphere case is the result of that same
   floating-point asymmetry acting consistently instead of being masked by
   the old single-test shortcut.

   Superseded on 2026-08-07: the background lattice no longer mirrors
   octants at all, so there are no mirrored copies to disagree. Both the
   counter and the placer now walk `P.axis_lattice`'s ranges and decide
   exclusion on the lattice point, and `place_if_free` is gone. The
   particle count for every case changed with that fix; see the WORK_LOG
   entry of that date. Later the same day the lattice moved another half
   spacing, so that no site stands on the wall the engine deletes at; that
   move leaves the site count untouched but shifts which sites a beam's
   exclusion sphere swallows, so a beam case's count can still differ by a
   few.

2. `02_BG_FLOW/MA15_D0P8_UNIF_COLD_BG7P3/main_groups.lua`
   expresses a case with a **drifting** background (`flow_Ma.x = 7.25`),
   exercising the group-by-role lookup in `callbacks.lua`/`bound_cond.lua`
   that case 1 (background at rest) cannot. That directory had no
   `lua_params_NEW.txt` reference (`main_new.lua` had never been run there),
   so both pipelines were run for the first time and diffed directly:
   `lua_params_new_reference.txt` (`main_new.lua`) vs
   `lua_params_groups.txt` (`main_groups.lua`). Full match, including the
   drift-specific fields: `h`, `tau`, `RL`, `Rb`/`Rg`/`Rt`, `Tb`/`Tg`/`Tt`,
   `Delta`/`Eps`, `W0`, `cloud_parts_num`, `backgr_vx=5000771.7018573`,
   `backgr_Ey0=0.016680915647144`, `flow_Ma_x=7.25`, `full_time_steps=323`,
   `total_parts_num=21162449`. `backgr_parts_num` matched exactly here
   (16974592 = 16974592) — this case's `cloud_R0` is much smaller than `h`,
   so the floating-point boundary effect behind case 1's +13 drift didn't
   trigger.
