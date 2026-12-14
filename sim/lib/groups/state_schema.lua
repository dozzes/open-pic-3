-- groups/state_schema.lua -- Contract for the group-based `state` table.
--
-- A case is one table: the run as a whole, plus a list of particle groups in
-- `state.groups[]`. Each group carries a `role` -- "beam" or "background" --
-- and the library dispatches on that role, never on the group's name.
--
-- Those two roles are the whole vocabulary because they are the whole
-- vocabulary of hybrid modelling: an ambient BACKGROUND plasma, and BEAMS
-- injected into it. An expanding cloud is a kind of beam -- a beam whose
-- velocities point outward in every direction instead of along one axis --
-- and so is a collimated jet, which is why both are role="beam" and differ
-- only in the region they fill (`config.geometry`) and where they are aimed
-- (`config.motion`).
--
-- Any number of beams plus exactly one background. One ion species (mi/Z) per
-- group: a group of mixed ion composition is not supported.
--
-- Validation runs at three levels -- the top-level table, each group's identity
-- fields, and each group's `config` -- with a schema per level below.
--
-- The same contract is written out in prose in sim/lib/groups/README.md, which
-- is the place to read it from: what a field left out means, and which settings
-- may stand together. The engine side of the parameters -- what each one does
-- once it reaches the solver -- is docs/guides/OpenPIC_User_Guide.md, sections 4 and
-- 5. This file is where the three of them have to agree, so a field added here
-- belongs in both of those as well.

local P = {}

-- ---------------------------------------------------------------------------
-- The schema tables
-- ---------------------------------------------------------------------------
-- A schema is a LIST of { name = ..., required = true | default = ... } entries,
-- and every one of them below describes a different LEVEL of the `state` table:
--
--   SCHEMA                  state.*                       -- the run as a whole
--   GROUP_SCHEMA            state.groups[i].*             -- species and sampling
--   CONFIG_SCHEMA_*         state.groups[i].config.*      -- physical state at t=0
--   FIELD_SCHEMA_*          state.magnetic_field.*        -- the ambient field
--
-- WHAT AN ENTRY SAYS ABOUT A MISSING FIELD is the difference between its three
-- forms, and a case author reads the entry for exactly that:
--
--   required = true         the case must state it; leaving it out prints a
--                           warning naming the field, and nothing is filled in.
--   default = <value>       the case may leave it out, and validation WRITES
--                           that value into `state` before the run. The value
--                           is then the one the parameter log and the
--                           applicability report carry, so what an omission
--                           means is stated here rather than inferred.
--   default = nil           the case may leave it out, and validation writes
--                           NOTHING. The field stays absent, groups/sim_core.lua
--                           forwards only the fields the case actually declared,
--                           and the number the run uses is the engine's own
--                           default from src/config/config.h.
--
-- The last form is the one to read carefully: `default = nil` is not "no
-- default" but "the default lives in the engine", and what that engine value
-- is depends on what the setting does.
--
-- A setting that TURNS A MECHANISM ON defaults to the mechanism being off:
-- `resistivity`, `hyper_resistivity`, `kappa_friction`, `Spitzer_Te_ref` and
-- `curl_grid_filter_strength` are 0.0, `Spitzer_Te_smooth_passes` is 0, and
-- `kappa_vacuum_gate`, `isotropic_curl_enabled`, `ohm_face_B_isotropic_enabled`
-- and `use_filtering` are false. So a case never has to disable what it does
-- not mention, and hyper-resistivity in particular is a filter NO run performs
-- unless its own deck states a positive eta4: apply_hyper_resistivity
-- (src/core/filters.cpp) returns before touching B whenever eta4 <= 0.
--
-- A setting that SHAPES A MECHANISM ALREADY RUNNING defaults to a working
-- value instead, and omitting it is a choice of that value rather than of
-- nothing: `Spitzer_eta_floor_mult` 1e-3 and `Spitzer_eta_ceil_mult` 2.5 bound
-- the Spitzer resistivity once thermal electrons ask for one,
-- `isotropic_curl_weight` is 1/24 and `curl_grid_filter_passes` is 1 once their
-- own switches are on, `random_seed` is 42 and `save_particle_diagnostics` is
-- true. The engine's header, src/config/config.h, is where each of these is
-- written down together with why it holds that value.
--
-- WHICH SETTINGS MAY STAND TOGETHER is the other half of what an entry does
-- not say, because a field is legal on its own and still meaningless beside
-- the one above it. The engine decides that in one place -- Parameters::is_valid,
-- src/config/config.cpp -- and it answers in three different ways, so a case
-- author should know which answer to expect before the run starts.
--
-- REFUSED, the run does not start:
--   * A negative `resistivity`, `hyper_resistivity`,
--     `electron_thermal_diffusivity`, `kappa_friction` or `Spitzer_Te_ref`,
--     and likewise a negative floor or ceiling multiplier. Zero is how each of
--     them is switched off; below zero the term does not weaken but reverses,
--     and it reverses fastest at the scale it exists to damp.
--   * `kappa_friction` without the field scale it is measured against. The
--     closure is the product of the two, so the engine refuses one without the
--     other; a case never writes the field scale itself, and
--     groups/sim_core.lua sends the ambient field alongside -- which is why a
--     positive friction in a case with no ambient field is refused there, one
--     level earlier, with the reason named.
--   * `isotropic_curl_enabled` together with `curl_grid_filter_strength`. They
--     are two different operators -- one smooths each difference ACROSS its own
--     axis, the other smooths the field ALONG every axis -- and composing them
--     is not implemented, so the pair is refused rather than silently resolved
--     into whichever ran.
--   * `isotropic_curl_enabled` with the spectral field solver, which has no
--     stencil for it to reshape. The flag would be logged and then ignored.
--   * `curl_grid_filter_strength` outside [0, 1]: past 1 the grid-scale part of
--     the field reaches the difference with its sign flipped rather than
--     removed, which is a different experiment from the one such a value is set
--     to run.
--   * A positive `curl_grid_filter_strength` with no passes left to apply it
--     in, and the mirror case -- `curl_grid_filter_sites` naming a single curl,
--     or `curl_grid_filter_compensated` asking for a compensation sweep, while
--     the filter itself is off. Each would describe in the log a shaping of an
--     operator that never ran.
--
-- WARNED AND IGNORED, the run starts and the setting does nothing:
--   * `isotropic_curl_weight` with its switch off, and
--     `curl_grid_filter_passes` with the strength at zero. Both are shape
--     parameters of a mechanism that is not running, so a scan over either
--     would compute the same point twice under two names.
--   * `Spitzer_eta_floor_mult`, `Spitzer_eta_ceil_mult` and
--     `Spitzer_Te_smooth_passes` with cold electrons or kappa friction: neither
--     closure evaluates the temperature-dependent eta law they modify.
--   * `kappa_vacuum_gate` without kappa friction: there is no closure to gate.
--
-- COUPLED, with warnings where the coupling changes the resolved eta and a
-- `Resistivity, as the run resolves it` block in the configuration dump:
--   * The kappa friction REPLACES the temperature-dependent law rather than
--     joining it: eta follows the local density alone, with no temperature
--     feedback, and the floor and ceiling -- being multiples of the declared
--     resistivity -- do not enter that mode. Only the stability wall still
--     binds it.
--   * `eta_constant` overrides the reference temperature outright, since that
--     is the engine's own switch for the law (groups/sim_core.lua sends zero).
--     The temperature itself is derived by the closure and is not a field of
--     this schema, so there is nothing for a case to state twice.
--   * The floor is applied BEFORE the ceiling, so a floor standing at or above
--     the ceiling leaves every cell at the ceiling: eta comes out uniform and
--     the run measures a constant resistivity at that ceiling, whatever
--     the case is named. The configuration dump resolves this and prints what
--     eta actually is, which is what to read before trusting a case name.
--   * The ceiling is the SMALLER of the declared multiple and the stability
--     wall, and that wall is written against the FIELD step. So raising the
--     multiple alone can change nothing, while `field_substeps` moves the wall
--     out without any resistivity setting being touched.
--   * `Spitzer_Te_smooth_passes` smooths the temperature the eta law reads, so
--     it means nothing to cold electrons or to the kappa mode, neither of which
--     evaluates that law.
--   * `kappa_vacuum_gate` is measured against the density floor, and with the
--     floor at zero the gate returns unity in every cell -- it is inert rather
--     than refused. It also presumes the kappa closure: with the friction off
--     there is nothing for it to confine.
--   * A positive reference temperature does a second thing besides scaling eta:
--     it pins the electron temperature in cells at the density floor and holds
--     the heat solver back there. Switching the law off with `eta_constant`
--     removes that pin as well.
--
-- For the ordinary Ohm solver, `hyper_resistivity` is a damping of B
-- applied once per ion step after the corrector, outside the curls entirely, so
-- it combines with either curl modification and with either field solver, and
-- its own stability limit is written against the ion step rather than the field
-- substep. The experimental edge-adjoint/pair operators and the synchronized
-- `save_energy_budget` ledger require hyper_resistivity=0, as well as cold
-- eta=kappa=chi=0, serial Boris, ordinary unfiltered FDTD and
-- MidpointPredictorCorrector. Their native guards remain authoritative;
-- measuring W_hyper_delta does not extend the ledger's supported models.
--
-- Identity is ONE table: which ion species a population consists of and how it
-- is sampled by macroparticles is asked in the same words of a beam and of the
-- background. What they start in at t=0 is not, so the config and field levels
-- are split by the KIND of thing described -- the role of the group, or the
-- shape of the field:
--
--   *_COMMON                accepted whatever the role or shape is
--   *_BEAM, *_BACKGROUND    accepted only on a group of that `role`
--   FIELD_SCHEMA_BY_SHAPE   accepted only for that field `shape`
--
-- Validation is always COMMON plus exactly one of the specific tables, and a
-- field outside that union is reported as unrecognized -- so declaring `Bratio`
-- on a uniform field, or `Ma` on the background, is caught as the mistake it is
-- instead of being silently ignored.
--
-- A missing required field prints a warning and the run continues, because a
-- case is a script a physicist edits between runs and stopping on the first
-- omission would hide the other four. An unrecognized field is a different
-- thing: nothing reads it, so whatever the case meant by it does not happen,
-- and the run that follows answers a question nobody asked. Those are collected
-- from all three levels and raised together at the end of P.validate.
--
-- An entry may also carry `derive_input = true`, which marks a field
-- physics.derive_scales() BUILDS THE SCALES FROM. Those are settled the moment
-- the scales are derived: h, tau and everything weighed against them describe
-- the values that were in the table at that point, so a case that changes one
-- afterwards runs one number and logs another. physics.check_post_derive_writes
-- refuses that, and the case states the field before the call instead. Every
-- other field stays writable until the run starts -- the duration, the mesh, a
-- resistivity, a diagnostic setting -- because the derivation does not read
-- them. For a field holding a table, `groups` and `magnetic_field`, what is
-- fixed is which table it is; the contents are the case's own to fill in before
-- the derivation, and mutating them after it is beyond what this can see.

-- Top-level scenario fields: everything that describes the run as a whole
-- rather than one particle population (see the group schemas below).
P.SCHEMA = {
    { name = "case_name",              required = true },
    { name = "groups",                 required = true, derive_input = true },

    -- The ambient magnetic field, as its own block -- see P.FIELD_SCHEMA_*.
    { name = "magnetic_field",         required = true, derive_input = true },

    { name = "magnetic_field_alg",     required = true, derive_input = true },

    -- Which electron closure the run uses -- see the block comment below.
    { name = "electrons",              required = true, derive_input = true },
    -- Te [eV] of electrons = "isothermal"; read by no other closure.
    { name = "electron_temperature_eV", default = nil },

    -- Explicit closure format. These tables are revalidated after case wrappers
    -- finish; legacy scalar knobs remain accepted only without this format.
    { name = "resistive_closure",              default = nil },
    { name = "rarefied_thermal_profile",       default = nil },
    { name = "case_contract",                  default = nil },

    -- THE GRID STEP, stated in exactly one of three ways -- see the block
    -- comment below.
    { name = "h",                             default = nil, derive_input = true },
    { name = "h_over_di",                     default = nil, derive_input = true },
    { name = "h_over_RL",                     default = nil, derive_input = true },

    -- HOW LONG THE RUN LASTS, and the mesh for the cases that state one -- see
    -- the block comment below. The duration is required, but checked in
    -- physics.build_domain(), since the case can only state it after
    -- physics.derive_scales() has run, i.e. after this validation.
    { name = "braking_times",                 default = nil },
    { name = "duration",                      default = nil },
    { name = "nodes_x",                       default = nil },
    { name = "nodes_y",                       default = nil },
    { name = "nodes_z",                       default = nil },

    -- A CAP ON THE STEP COUNT, an integer or nil: the run computes
    -- min(duration/tau, max_time_steps) steps. The duration states the physics;
    -- this states a test -- a smoke run of an MPI deck, a two-branch RNG
    -- comparison, a PSTD sanity check -- where the point is the machinery, not
    -- the plasma. A physics case leaves it nil. (OPENPIC_MAX_STEPS states the
    -- same cap from the environment, without editing the deck.)
    { name = "max_time_steps",                default = nil },

    { name = "tau_factor",                    default = 0.2, derive_input = true },

    -- HOW MANY PIECES THE FIELD ADVANCE IS CUT INTO within one ion step, an
    -- integer >= 1 or the string "auto". The particles and the field are not
    -- limited by the same thing: the particles need a step short enough to
    -- cross less than a cell and to resolve a gyration, while the field also
    -- carries whistlers, whose frequency grows as k^2, so its own limit falls
    -- as h^2 * n / B and can land far below the ion one wherever the field is
    -- strong or the plasma is rarefied. Making the whole step short enough for
    -- the whistlers then pays for a grid property with particle pushes, which
    -- are the expensive part of a step.
    --
    -- With N > 1 each half step is advanced in N pieces of tau/(2N), with the
    -- electron velocity and E recomputed between the pieces and the ion moments
    -- held fixed, so the ions still see one field per step. The whistler branch
    -- has no threshold to stay under -- the operator is skew, so it amplifies at
    -- every step and what the step buys is a growth RATE, one that falls in
    -- proportion to the step -- and so N substeps cut whistler-driven growth by
    -- a factor N. The cost is N grid sweeps and N boundary-condition passes,
    -- not N particle pushes.
    --
    -- "auto" asks for the smallest N that takes the whistler limit out of the
    -- ion step entirely, i.e. leaves tau set by the flow CFL and the gyration.
    -- The default 1 is the scheme as it was before subcycling existed.
    --
    -- It has to be stated before the scales are derived, and the marker below is
    -- what holds the case to that: the count divides tau, so it decides both the
    -- ion step and the field step, and every stability margin the log prints is
    -- weighed against the pair. Named after the derivation, it would reach the
    -- engine and nothing else -- the run would advance the field in pieces its
    -- own checks knew nothing about.
    { name = "field_substeps",                default = 1, derive_input = true },
    -- Which method takes ONE of those pieces: FieldTimeIntegrator's
    -- MidpointPredictorCorrector (nil leaves the engine's default) or SSPRK3.
    -- It is not a derive input, and deliberately so: physics.lua sizes tau and
    -- the substep count without consulting it, so the two integrators can be
    -- compared at an identical tau and tau_field, which is the only thing that
    -- makes such a pair a control. See docs/model/OpenPIC_Model_and_Algorithm.md 5.4
    -- for what each does and for the whistler margin SSPRK3 needs (2/pi).
    { name = "field_time_integrator",         default = nil },
    { name = "save_divb_diagnostics",         default = false },
    { name = "save_energy_budget",            default = false },
    -- The flow background deposited again turned by 22.5, 45 and 67.5 degrees
    -- about the first beam axis, written under ./observer_turns beside the z
    -- planes; tools/observer_split.py separates from them the part of the
    -- wall m=4 locked to the grid. Diagnostic only, the run is unchanged.
    { name = "save_observer_turns",           default = false },
    { name = "scatter_alg",                   default = nil },
    -- WHAT A SAVE STEP WRITES, planes and the levels they are cut at -- see the
    -- block comment below.
    { name = "grid_output",                   default = "z" },

    -- "outermost" (default) or "central"; see the comment in groups/diag.lua.
    -- Every completed series was measured with the default, so changing it
    -- makes a run's live radius incomparable with the existing ones.
    { name = "front_crossing",                default = "outermost" },

    -- THE DENSITY FLOOR, as a fraction of the background density: the smallest
    -- NP a cell is allowed to hold. It is not merely a guard on the 1/n
    -- divisions of Ohm's law. A cell that reaches it is flagged `floored()`, and
    -- the solver then zeroes E on that cell's faces, which by Faraday freezes B
    -- there. So the floor decides how much of a rarefied region is computed at
    -- all rather than held fixed, and past a body it decides whether there is a
    -- wake: at the default a magnetotail, whose density runs one to two orders
    -- below the wind, sits entirely underneath it.
    --
    -- The default is the value every completed series was run at, so a case that
    -- changes it is no longer comparable with them. Shot noise bounds it from
    -- above, since a background cell fluctuating below the floor fractures
    -- (applicability check 5 weighs 3*sigma against 1 - density_floor); the same
    -- 1/n divisions bound it from below, growing without limit as it falls.
    { name = "density_floor",                 default = 0.3 },

    -- WHICH RULE PUTS THAT FLOOR WHERE IT IS. The fraction above is one of two
    -- answers and they are mutually exclusive: the engine runs whichever this
    -- field names, and the other one's arithmetic never happens.
    --
    -- "min_density", the default, floors every cell at the single number
    -- `density_floor` states. It is a constant of the run, known before the run
    -- starts, and it is what every completed series was measured with.
    --
    -- "local_cfl" works the floor out per cell from the field that cell holds:
    --
    --     n_min = 1.5 * B^2 * (tau_field/2)^2 / (4*pi*h^2*m_i),
    --
    -- which is the Alfven Courant condition v_A * tau_field/2 <= h/sqrt(1.5)
    -- rearranged into a density. A cell is floored exactly when its own Alfven
    -- speed would carry a signal further than the mesh can follow in half a
    -- field step, so the floor rises as B compresses instead of standing still
    -- while it does. That is the failure the "B/B0 at density floor" line of
    -- the applicability block counts down to under a stated floor: a
    -- diamagnetic cavity wall reaching four times B0 over a cell pinned at 0.3
    -- of the background carries the run past a limit the stated floor knows
    -- nothing about. m_i there is the heaviest group's mass and the density
    -- compared against it is the electron one, so in a plasma of mixed masses
    -- the rearrangement is approximate.
    --
    -- What the second rule costs. The floor stops being one number that can be
    -- printed: `density_floor` no longer describes the emptiest computed cell,
    -- although it still sets dens_cutoff, which the resistivity, the heat
    -- solver's C_e and the kappa gate go on clamping with. And what is guarded
    -- is the Alfven condition alone -- on a mesh that resolves c/w_pi the
    -- whistler branch is the faster one and this floor does not bound it. Check
    -- 1 of the applicability block is what separates the two: in the coarse
    -- regime it reports "whistlers cut off, Alfven CFL" and this rule is then
    -- the whole limit; in the resolving regime it is half of it.
    --
    -- No completed series ran with anything but the default, so a case that
    -- changes it is not comparable with them on any density-dependent quantity.
    { name = "density_floor_rule",            default = "min_density" },

    -- WHAT THE SOLVER DOES IN A CELL THAT HAS REACHED THAT FLOOR. Two readings
    -- of such a cell are possible and a run has to pick one.
    --
    -- true, the default, freezes it: E is set to zero on every face the cell
    -- touches, and since Faraday advances B by -c*curl(E), the magnetic field
    -- inside stops moving. The reading behind that is that a cell whose density
    -- was assigned rather than measured carries nothing the hybrid equations
    -- can be run on, so running them would be inventing a field.
    --
    -- false runs Ohm's law there as it does anywhere else, on the floored
    -- density. The floor then does the work a floor is for: it bounds the
    -- electron velocity Ue = Ui - c*curl(B)/(4*pi*e*n) from above rather than
    -- switching the field off, which is what Amano, Higashimori & Shirakawa
    -- (J. Comput. Phys. 275, 2014) put in place of an on/off test.
    --
    -- What decides between them is what the emptied region IS. Freezing is
    -- right where there is no plasma at all -- inside a body, which is marked
    -- separately and stays frozen whichever way this is set. It is wrong for a
    -- cavity a magnetic piston has swept out: that is rarefied plasma, and its
    -- field should be free to be expelled along with it. Pinning it at the
    -- value it started with while the shell outside compresses builds a rim,
    -- one cell thick, across which E jumps to zero, and Faraday turns that jump
    -- into dB/dt ~ c*E/h. There is no tau in that expression, so no field step
    -- is short enough to help; a run that fails at the same physical time
    -- however finely the field is stepped is failing on this and not on the
    -- step.
    --
    -- Every completed series ran at the default, so a case that changes it is
    -- no longer comparable with them.
    { name = "freeze_empty_cell_field",       default = true },

    { name = "Spitzer_eta_floor_mult",        default = nil },
    { name = "Spitzer_eta_ceil_mult",         default = nil },
    { name = "Spitzer_Te_smooth_passes",      default = nil },
    -- Whether eta stays at the declared `resistivity`, instead of following the
    -- electron temperature. The law the engine runs is
    -- eta = resistivity * (Te_ref/Te)^1.5, and its reference temperature is set
    -- by the closure (physics.derive_scales), not by the case: rescaling
    -- Te_ref^1.5 is the same statement as rescaling `resistivity`, so a
    -- user-facing Te_ref would be a second name for a parameter the case
    -- already has. The one independent choice left is whether the law runs at
    -- all; true switches it off, nil/false leaves it in force.
    { name = "eta_constant",                  default = nil },

    -- WHICH SPATIAL FORM OF OHM'S LAW THE RUN USES. One value, not a set of
    -- booleans a case had to keep consistent:
    --
    --   OhmLaw.Standard    the production operator, and what every completed
    --                      series before 2026-09 ran. Its motional term reads
    --                      B through a two-point average along ONE axis, and
    --                      that single direction is the order-h^2 four-fold
    --                      seed the causal study traced.
    --   OhmLaw.AdjointA2   mutually adjoint face/edge transfers, so the spatial
    --                      work sum((Jdep-Jcurl)*E) is zero before boundary
    --                      callbacks. A spatial identity, not a time-discrete
    --                      energy guarantee.
    --   OhmLaw.Pair        AdjointA2 plus the symmetric pair midpoint: the two
    --                      coupled current components read one shared density
    --                      and magnetic field between them, so their work on
    --                      each other cancels in exact arithmetic; floating-
    --                      point evaluation leaves roundoff in the work sum.
    --
    -- Standard remains the default. The other two are the causal
    -- experiment of series 40-43 and neither may become the default before the
    -- spatial convergence says which one a refined grid agrees with. Both
    -- replace only the motional term: the pressure and resistive terms, and the
    -- heat the latter hands the electrons, are Standard's, and the current is
    -- formed with the curl the case chose (plain, isotropic or filtered). The
    -- one refusal left is `ohm_face_B_isotropic_enabled`, which smooths a face
    -- average of B that neither of them takes. The work identity covers the
    -- motional term only; the energy ledgers keep their own, narrower list.
    { name = "ohm_law",                       default = nil },

    -- EXPERIMENTAL OHM VARIANTS. Retain the distinct operators and their
    -- controls for reproducibility. Their presence in the interface does not
    -- establish accuracy for other initial conditions or resolved scales.
    --
    -- The first two are variants OF `OhmLaw.AdjointA2`: Standard has no paired
    -- stencil for either to reshape, and Pair is by definition the plain A2
    -- stencil plus the midpoint, so under any other law each would describe an
    -- operator that did not run. They also exclude each other.
    --
    -- Order of the paired face/edge interpolation -- 2 or 4, and NOT the order
    -- of the Yee curl. Order 4 has negative interpolation weights; in the
    -- sharp initial condition of series 39 it multiplied initial electric
    -- m=4 by 11.14. That result does not exclude its use on smooth profiles.
    { name = "ohm_experimental_interpolation_order", default = 2 },
    -- Symmetric face-density normalization around the paired A2 stencil.
    -- Tested in short initial and frozen late-profile controls; those do not
    -- establish improvement over a full cavity evolution. See
    -- docs/q4/results/Q4_Initial_Electric_Seed_2026-09-17.md.
    { name = "ohm_experimental_density_split", default = false },
    -- Pair order 2: B in the shared pair coefficient also takes the two
    -- neighbouring edges along its own axis, weights 1/6, 2/3, 1/6. With the
    -- pair point at q=1/3 this makes the second-order transport error
    -- isotropic for any direction of B (docs/paper/check_pair2_3d_error.py).
    -- Whistler dispersion about a uniform field is unchanged. Not yet run.
    { name = "ohm_pair_axial_isotropy", default = false },
    -- Q* Pair4 Q; periodic bits x=1,y=2,z=4. Unset axes use zero padding.
    { name = "ohm_experimental_spectral_correction", default = false },
    { name = "ohm_experimental_compatible_curl", default = false },
    { name = "ohm_spectral_periodic_axes", default = 0 },
    -- The third one stands apart from the two above: it is a competing remedy
    -- to the laws rather than a variant of one. A transverse pass over the
    -- magnetic field that the motional term reads at a face, which makes the
    -- leading interpolation remainder isotropic in the relevant coordinate
    -- plane for smooth fields. This is not isotropy of the full PIC scheme.
    -- It reshapes the same interpolation the
    -- non-standard laws replace, so it works only under `OhmLaw.Standard` and
    -- the other two refuse it. Its name is the one the main working copy uses
    -- for the same field, and it is deliberately left unchanged there.
    { name = "ohm_face_B_isotropic_enabled",  default = nil },

    -- THE CURL. A setting of its own, asked separately from the law and from
    -- the filter below, so that what the curl accounts for can be measured
    -- without changing either of them.
    { name = "isotropic_curl_enabled",        default = nil },
    -- The transverse smoothing weight g of that curl. Only the engine default,
    -- 1/24, cancels the anisotropic term; a case names another value to scan
    -- how much of what it sees is the solver's anisotropy. Ignored unless
    -- isotropic_curl_enabled is true, since g = 0 is that flag off.
    { name = "isotropic_curl_weight",         default = nil },

    -- THE FILTER. Its own setting again, stated as a strength, the curls it
    -- is in force for, and a number of passes, so that each of the three can
    -- be varied without disturbing the other two or the two settings above.
    -- The other curl modification, and the opposite idea: the differences stay
    -- the plain Yee ones and what changes is what they are taken of -- a copy of
    -- the field smoothed along every axis, so that the operator stops seeing
    -- cell-scale structure. The strength is the blend of the (1,2,1)/4 kernel
    -- into the identity: 0 is the untouched solver, 1 makes a corrugation one
    -- cell wide produce no force at all. The field in the grid is not altered,
    -- and the two curl modifications cannot be combined.
    { name = "curl_grid_filter_strength",     default = nil },
    { name = "curl_grid_filter_passes",       default = nil },
    -- Which of the solver's curls the two settings above are in force for, as a
    -- `CurlFilterSites` value. Omitting it -- what every physics case does --
    -- leaves the filter in every curl, which is what it has meant since it was
    -- written. The single-curl values `Faraday` and `Ohm` exist for one
    -- experiment: they separate the two paths by which cell-scale structure can
    -- reach the front, the one through the advance of B and the one through the
    -- electron velocity, and answer whether either alone accounts for the mode.
    { name = "curl_grid_filter_sites",        default = nil },
    -- Whether each smoothing pass is followed by its compensation sweep. The
    -- pass alone attenuates far past the cell it is aimed at -- a wave eight
    -- cells long keeps 0.854 of its amplitude, and the front's own ramp is
    -- thinner than that -- so the front comes out wider than it should. The
    -- sweep is the same kernel at the opposite weight: it restores those scales
    -- (0.979 at eight cells) and leaves the cell-scale null exactly where it
    -- was. Omitting it reproduces the runs that established the suppression.
    { name = "curl_grid_filter_compensated",  default = nil },
    -- The friction coefficient itself, and the only number the kappa closure
    -- takes from the case. The field scale that stands beside it in
    -- eta = kappa*B_ref/(c*e*n_e) is deliberately NOT a field here: it is the
    -- ambient field, which P.ambient_field already answers for every shape, and
    -- groups/sim_core.lua sends it from there. Stating it a second time is what
    -- this list used to allow, and since only the product kappa*B_ref ever
    -- reaches a formula, the second statement was never a second degree of
    -- freedom -- only a hand-written copy of B0 that nothing checked, so that a
    -- case which changed its field and forgot the copy kept eta on the old
    -- scale with nothing in the log to say so.
    { name = "kappa_friction",                default = nil },
    -- Confines the kappa closure to cells at the density floor. The closure
    -- damps the grid whistler at any density, but the energy it takes goes where
    -- the current is, which is the dense wall of the cavity rather than the
    -- emptied cavity it was turned on for; on the KI-1 super-jet case that came
    -- to 39% of the plume's energy. See kappa_vacuum_gate in src/config/config.h
    -- for the gate's shape and why it is centred above the floor.
    { name = "kappa_vacuum_gate",             default = nil },
    -- eta4 of the induction filter dB/dt = -(eta4*c^2/4pi)*Lap^2(B), applied
    -- once per ion step after the B corrector. Off unless the case states it:
    -- the engine's value is zero and the filter returns at zero, so the decks
    -- that use it size it on the cell themselves, as
    -- d4 * 4*pi*h^4 / (c^2*tau) with d4 of order 0.01. It is not a term of
    -- Ohm's law and no particle is pushed by it -- see src/config/config.h for
    -- the measurement that settled that.
    { name = "hyper_resistivity",             default = nil },
    { name = "resistivity",                   default = nil },
    { name = "random_seed",                   default = nil },
    { name = "verbosity_level",               default = nil },
    -- Smoothing of the accumulated moments (density and current) every tenth
    -- step, the engine's filter_sources. Off by default; one exclusion-test
    -- case turns it on to ask whether the m=4 mode survives it.
    { name = "use_filtering",                 default = nil },
    { name = "save_particle_diagnostics",     default = nil },
    { name = "save_time_steps",               default = 10 },
    { name = "electron_thermal_diffusivity", default = nil },
}

-- THE ELECTRONS are a massless fluid rather than a particle group, so the case
-- does not describe them the way it describes the ion populations; it names the
-- closure they are carried with:
--
--   electrons = "cold"     no electron pressure, Te held at zero -- the field
--                          is then advanced by the ion motion alone
--   electrons = "thermal"  a 1 eV electron fluid with the Spitzer resistivity
--                          and the electron pressure gradient that go with it
--   electrons = "isothermal"  Te = electron_temperature_eV everywhere for the
--                          whole run (Hybrid-VPIC's eos_gamma = 1): the pressure
--                          gradient k_B Te grad n, no energy equation, and only
--                          the resistivity the case states
--
-- A run always has electrons and always needs a closure for them, so this is a
-- choice OF a model rather than the switching on of a feature. Whether the
-- thermal knobs below (electron_thermal_diffusivity, Spitzer_*,
-- hyper_resistivity, kappa_*) mean anything at all follows from this one word.
--
-- `resistivity` is deliberately NOT one of them. It is a separate term of Ohm's
-- law from the electron pressure, and the closure only supplies the value a
-- case leaves unstated: zero for cold electrons, the Spitzer value for thermal
-- ones. A case may state its own alongside either closure, and the usual reason
-- to is anomalous rather than physical -- a resistivity sized on the cell,
-- there to erase a current layer thinner than the grid can resolve. Being a
-- property of the grid, it has nothing to do with the electron temperature the
-- closure names, and the physical Spitzer value is millions of times too small
-- to do that job.

-- WHAT A SAVE STEP WRITES is one setting, `grid_output`, because "a slice",
-- "every level of a direction" and "the whole box" are three ways of asking for
-- the same volume and only one of them can be the answer:
--
--   grid_output = "z"                    the equatorial slice, one file per step
--   grid_output = "xz"                   two slices
--   grid_output = "z=120"                that slice cut at node 120
--   grid_output = "volume"               the whole box, one file per step
--   grid_output = { "z=120", "volume" }  both
--   grid_output = "none"                 no grid output at all
--
-- Where a slice is cut is part of the slice, not a setting beside it: a bare
-- direction is cut through the CENTER OF THE FIRST BEAM, or through the box
-- center in a case with no beam, and `"z=120"` names the level to cut at. The
-- engine writes the levels named here and no others.
--
-- Whatever is written is written for the total grid AND for each particle group
-- separately (`all_z_*`, `cloud_z_*`, `backgr_z_*`): which population carries
-- the density a slice shows is a physical question the total cannot answer.

--- Reads `grid_output` into what a save step can contain: `.x`, `.y`, `.z` and
--- `.volume` booleans, plus `.node.x/.y/.z` -- the level a slice is cut at, or
--- nil where the case left the choice to the library. Returns nil and a message
--- naming what is wrong with the value instead. groups/sim_core.lua raises on
--- that message, fills the missing nodes and stores the canonical list back, so
--- what it hands the engine and what groups/diag.lua keeps on disk are the same
--- answer to the same question.
function P.parse_grid_output(value)
    local items
    if type(value) == "string" then
        items = { value }
    elseif type(value) == "table" then
        items = value
    else
        return nil, "must be a string or a list of strings, got " .. type(value)
    end

    local wants = { x = false, y = false, z = false, volume = false,
                    node = { x = nil, y = nil, z = nil } }
    for _, item in ipairs(items) do
        if type(item) ~= "string" then
            return nil, "every entry must be a string, got " .. type(item)
        elseif item == "volume" then
            wants.volume = true
        elseif item == "none" then
            -- "none" is the whole answer to "what is written", so combining it
            -- with a direction is a contradiction rather than a subtraction.
            if #items > 1 then
                return nil, '"none" says the save step writes no grid at all '
                            .. "and cannot be combined with anything else"
            end
        elseif item:match("^[xyz]+$") then
            for axis in item:gmatch("[xyz]") do wants[axis] = true end
        else
            local axis, node = item:match("^([xyz])=(%d+)$")
            if axis ~= nil then
                wants[axis] = true
                wants.node[axis] = tonumber(node)
            else
                -- A node belongs to ONE plane. "xz=120" would put the same
                -- level number in two directions, which is a coincidence rather
                -- than a statement, so the case has to write it out as one.
                local axes, shared = item:match("^([xyz][xyz]+)=(%d+)$")
                if axes ~= nil then
                    local spelled = {}
                    for a in axes:gmatch("[xyz]") do
                        spelled[#spelled + 1] = string.format('"%s=%s"', a, shared)
                    end
                    return nil, string.format(
                        "%q cuts %d directions at one level number; say which "
                        .. "plane each level belongs to: { %s }",
                        item, #spelled, table.concat(spelled, ", "))
                end
                return nil, string.format(
                    '%q is not a direction ("x", "y", "z" or a combination such '
                    .. 'as "xz"), a direction with the node to cut it at '
                    .. '(such as "z=120"), "volume" or "none"', item)
            end
        end
    end
    return wants
end

--- The canonical spelling of what P.parse_grid_output() read: directions in xyz
--- order, each with the node it is cut at, then "volume" -- or "none" when the
--- step writes nothing. Every node is spelled out, so the setup table and
--- lua_params.txt name the planes the engine was actually given.
function P.grid_output_canonical(wants)
    local canonical = {}
    for _, axis in ipairs({ "x", "y", "z" }) do
        if wants[axis] then
            canonical[#canonical + 1] = wants.node[axis]
                and string.format("%s=%d", axis, wants.node[axis]) or axis
        end
    end
    if wants.volume then canonical[#canonical + 1] = "volume" end
    if #canonical == 0 then canonical = { "none" } end
    return canonical
end

-- THE GRID STEP is stated by the case in exactly one of three ways:
--
--   h_over_RL = 0.1       resolve the physics: the cell as a fraction of the
--                         smallest beam Larmor radius (0.1 is the
--                         ten-cells-per-radius convention)
--   h_over_di = 0.5       the cell as a multiple of the background ion inertial
--                         length c/Wpi
--   h         = 2.277077  the cell itself, in cm
--
-- All three name `h` and differ only in the yardstick, so stating two of them is
-- a contradiction rather than extra detail. None of them is clamped: a step
-- below the inertial length is a legitimate regime, and applicability check #1
-- is where it is judged. A resolution scan varies the step,
-- and for it the step IS the independent variable, which is why the third form
-- exists at all.
local GRID_STEP_FIELDS = { "h_over_RL", "h_over_di", "h" }

-- HOW LONG THE RUN LASTS is the one thing a case says about the domain, in
-- exactly one of two ways:
--
--   braking_times = 1.5     the clock of an expansion being stopped: 1.5 times
--                           the braking time Tt of the beam that brakes first
--   duration      = 3.4e-3  a time in seconds, for a run whose clock is
--                           something else -- a number of cyclotron periods, a
--                           wave transit
--
-- THE BOX follows from it and is not stated. The plasma that reaches furthest
-- starts at the edge of a beam and never slows down, so the smallest box the
-- stated duration can be computed in has
--
--   half-side = R_max + V_domain_max * duration
--
-- and that is the box the library builds: a cube, snapped to `h`, with odd node
-- counts. There is no margin factor to tune, because "how long to compute" then
-- fixes "how much room to give" -- one number, one box, no way for the two to
-- disagree.
--
-- A case whose statement of the problem IS a mesh overrides that and writes the
-- counts itself:
--
--   nodes_x, nodes_y, nodes_z = 155, 77, 77   another code's grid to match, a
--                                             box deliberately wider than the
--                                             run needs, an anisotropic box for
--                                             a directed flow. All three are
--                                             stated: the box need not be a
--                                             cube, so two of them cannot be
--                                             read off the third, and each must
--                                             be odd.
--
-- Every count is odd because the group centers sit on the box's center node.
-- A derived count is made odd; a stated even count is an error rather than a
-- number the library silently increments.
--
-- The scales the duration is taken over exist only once
-- physics.derive_scales(state) has run, so this line sits below it rather than
-- up top with the rest of the settings, and sim_core.run(state) builds the grid
-- from it:
--
--   local physics = require("physics")
--   physics.derive_scales(state)
--   state.braking_times = 4.0
--   require("sim_core").run(state)

-- The magnetic field gets a block of its own for the same reason the groups do:
-- almost nothing about it is common to all cases. A VECTOR is the entire
-- statement of a uniform field and is meaningless for a dipole, whose strength
-- is a magnitude at one reference point; conversely Bratio, dipole_x and
-- planet_radius_h mean nothing for a uniform field. In a block, a case declares
-- only the fields its own field shape actually uses, and the direction of a
-- uniform field is in the vector rather than in a shape name and a tilt angle.
--
--   state.magnetic_field = { B0 = { x = 0.0, y = 0.0, z = 100.0 } }
--   state.magnetic_field = { shape = "dipole_pole", B_ref = 100.0, Bratio = 200 }
--
-- Whatever the shape, the block states the field magnitude the derived plasma
-- quantities are built from (V_A0, Wci, RL, Rb, the E/B normalization scales):
-- |B0| for a uniform field, B_ref for a dipole. Coils are the exception: the
-- field at the anchor follows from the coils themselves and is not restated.
P.FIELD_SCHEMA_COMMON = {
    { name = "shape",            default = "uniform" },
}

-- Per-shape fields. Every dipole here is built about the z axis, so none of
-- them takes a direction -- only the reference magnitude B_ref, whose reference
-- POINT differs from shape to shape (see em_field.lua), and its own geometry.
P.FIELD_SCHEMA_BY_SHAPE = {
    uniform = {
        -- The field itself, in Gauss: magnitude and direction in one object.
        { name = "B0",               required = true },  -- { x = , y = , z = }
    },
    dipole_pole = {
        { name = "B_ref",            required = true },  -- |B| at the box center
        { name = "Bratio",           default = 100 },    -- B_bottom/B_top along z
    },
    dipole_equator = {
        { name = "B_ref",            required = true },  -- |B| at the box center
        { name = "Bratio",           default = 100 },    -- B_max/B_min along x
        { name = "dipole_x",         default = 0 },      -- 0 -> derived from Bratio
    },
    planet_dipole = {
        { name = "B_ref",            required = true },  -- |B| at the equatorial surface
        { name = "planet_radius_h",  default = 10 },     -- planet body radius in cells
        { name = "planet_at_Rt",     default = false },  -- offset the planet by the braking radius
    },
    planet_dipole_imf = {
        -- The only shape that states two fields, because a body in a wind has
        -- two: B_ref belongs to the body and B0 to the plasma streaming past
        -- it. They are not interchangeable -- B0 is what fixes the wind's
        -- Alfven speed, its gyrofrequency and the Mach number its flow is
        -- stated in, while B_ref only says how hard the body pushes back -- and
        -- in a magnetosphere they differ by two or three orders of magnitude.
        { name = "B_ref",            required = true },  -- |B| at the equatorial surface
        { name = "B0",               required = true },  -- ambient (IMF) vector { x = , y = , z = }
        { name = "planet_radius_h",  default = 10 },     -- body radius in cells
    },
    center_magnetic_dipole_field = {
        -- Here the reference field is the UNIFORM Bz the dipole is superimposed
        -- on; em_field.lua superimposes along z only, hence a scalar.
        { name = "B_ref",            required = true },
        { name = "moment",           default = 0.0 },    -- dipole moment [G*cm^3]
    },
    coils = {
        -- Coaxial circular loops on the z axis through the anchor, each
        -- { z = offset from the anchor [cm], radius = [cm], current = [A] }.
        -- No B_ref: the field at the anchor follows from the coils (see
        -- ambient_field below), and stating it again could only disagree.
        { name = "coils",            required = true },
        -- Wire radius in cells: bounds the 1/d field near a wire, and the
        -- cells inside it are the coil (absorptive, solid). It also sets the
        -- peak field and with it tau, which scales as this radius.
        { name = "wire_radius_h",    default = 1 },
    },
}

-- A group table has two levels, and the split is the point of the schema:
--
--   top level  -- WHAT this population is and HOW IT IS SAMPLED: which ion
--                 species it consists of (`mi`/`Z`), and how those ions are
--                 represented by macroparticles -- `macro_on_step`,
--                 `macro_packing`, and the randomization flags
--                 `jitter_enabled`/`shell_random_phase_enabled`, plus the
--                 derived `macro_num`/`macro_dist`/`ni`.
--   .config    -- WHAT PHYSICAL STATE it starts in at t=0: the shape, size,
--                 content, speed and density profile of the population.
--
-- The dividing line is NOT "read once vs. read every step" -- everything here
-- is read at setup, and the macroparticle positions it produces, jittered or
-- not, persist for the whole run. The line is what the field describes: a
-- `config` field would still mean something in a CONTINUUM formulation of the
-- same problem, where there are no particles at all -- a sphere of radius Rx
-- holding `particles_num` ions and moving at Mach `Ma`, a background of a given
-- `density`, are statements about the plasma. The top-level sampling fields
-- mean nothing outside PIC: `macro_packing` chooses between two ways to fill
-- the SAME sphere with macroparticles, and `jitter_dist` is literally half of
-- `macro_dist` (see init_particles.lua).
--
-- Hence `config.geometry` names the region the population occupies
-- ("ellipsoid" / "cone" / "uniform_lattice") and never the packing: the former
-- value "sphere_shells" conflated the two, since shells and a cubic lattice
-- fill the very same sphere. For the same reason it does not name where the
-- velocities point either -- that is `config.motion`, and the two are
-- independent (see WHICH BEAMS THERE CAN BE below).
--
-- Naming: `particles_num`/`density` count PHYSICAL ions; everything about the
-- PIC sampling of them says "macro", so no two fields differ only by "parts"
-- vs "particles".

-- Identity and sampling fields, recognized on every group whatever its role:
-- which ion species the population consists of and how it is represented by
-- macroparticles is the same question for a beam and for the background.
P.GROUP_SCHEMA = {
    -- Label for logs, diagnostics and per-group output files. Free-form: the
    -- library never branches on it -- that is what `role` is for.
    { name = "name",             required = true },

    -- Which of the two kinds of population this is -- the pair hybrid modelling
    -- is built on -- and hence which physics the library derives for it and how
    -- the engine treats its boundary:
    --   "background" -- the ambient plasma the box is filled with. Exactly one
    --                   group must have it. It alone sets the scales everything
    --                   else is measured against: V_A0, the cell size h through
    --                   its inertial length c/Wpi, the density cutoff, and the
    --                   output normalizations. Its walls are open (FlowBackground).
    --   "beam"       -- a population launched into that ambient plasma. Any
    --                   number of them. For each, the library derives the scales
    --                   of its interaction with the background -- Larmor radius,
    --                   braking radii Rb/Rb1/Rg and times Tb/Tg/Tt, Delta, Eps
    --                   -- and places it at the center of the box.
    --                   An expanding cloud is one of these: a beam is a
    --                   population moving through the background at its own
    --                   speed, and whether its velocities point along one axis
    --                   (`config.motion = "directed"`) or outward in every
    --                   direction (`"radial"`), and whether it fills an
    --                   ellipsoid or a cone, changes the shape of the region and
    --                   the aim of the velocities, not the kind of population.
    { name = "role",             required = true },

    -- Ion mass in grams -- the mass of ONE physical ion of the species, not of
    -- a macroparticle (cgs.mp for protons, 27 * cgs.mp for Al-27, ...).
    { name = "mi",               required = true },

    -- Ion charge STATE: the charge of one physical ion is Z * e, so Z = 1 for
    -- singly ionized species. It is not a macroparticle weight and not the
    -- atomic number: an Al-27 population ionized once has mi = 27 * cgs.mp and
    -- Z = 1. Z enters every charge-to-mass scale of the group -- the plasma
    -- and cyclotron frequencies, the Larmor radius -- and, for the background,
    -- the electron density n_e = Z * n_i that the mass-loading radius uses.
    { name = "Z",                required = true },

    -- Macroparticles per cell EDGE, so a group carries macro_on_step^3 of them
    -- per cell and its sampling noise is macro_on_step^(-3/2).
    { name = "macro_on_step",    required = true },
    -- How those macroparticles are arranged inside the region the group
    -- occupies: "lattice" = a cubic grid of them, "shells" = concentric
    -- spherical shells. The region itself is `config.geometry` -- both packings
    -- fill the very same sphere.
    { name = "macro_packing",    default = "lattice" },

    -- Displace each macroparticle by a random offset of up to half the spacing
    -- between them, to break the periodicity of the perfect lattice.
    { name = "jitter_enabled",   default = false },

    -- macro_packing = "shells" only: rotate each shell by a random azimuth
    -- instead of starting every one of them at the same angle, which otherwise
    -- leaves the shells phase-locked into radial spokes.
    { name = "shell_random_phase_enabled", default = nil },

    -- Write this group's macroparticles (position, velocity, local B and E) to
    -- a file on every save step, next to the grid dumps. Off by default: a
    -- group of millions of macroparticles writes gigabytes per step. It is what
    -- a per-particle quantity, such as the momentum a nozzle turns into thrust,
    -- is measured from; the engine writes nothing unless
    -- state.save_particle_diagnostics is on as well.
    { name = "save_particles",   default = false },

    -- The physical state this population starts in at t = 0 -- its shape, size,
    -- content, speed, density profile. Everything above describes the species
    -- and the PIC sampling of it; everything in `config` would still mean
    -- something in a continuum model with no particles at all. See the block
    -- comment above, and CONFIG_SCHEMA_* below for the accepted fields.
    { name = "config",           required = true },
}

-- config fields recognized on any group, regardless of role.
P.CONFIG_SCHEMA_COMMON = {
    -- "ellipsoid" | "cone" (beams) | "uniform_lattice" (background) -- the
    -- region occupied, and only that: not the macroparticle packing inside it
    -- (`macro_packing`), and not where the velocities point (`motion`).
    { name = "geometry",         required = true },
    -- Ion temperature [eV]: a Maxwellian of width sqrt(T/mi) about the group
    -- velocity (groups/thermal.lua); a warm background is refilled through all faces.
    { name = "temperature_eV",   default = 0.0 },
}

-- ---------------------------------------------------------------------------
-- WHICH BEAMS THERE CAN BE
-- ---------------------------------------------------------------------------
-- A beam is any population that starts out moving through the background at
-- its own speed. TWO independent things tell one beam from another, and the
-- schema asks about them separately instead of folding both into a single name:
--
--   config.geometry   the REGION it fills at t = 0;
--   config.motion     where its VELOCITIES POINT inside that region.
--
-- A single name for both -- "spherical_cloud", "directed_jet" -- leaves whole
-- families of beam inexpressible: an elongated release, a jet that widens as it
-- travels, a compact plasmoid moving as a body. Two regions and two aimings
-- generate all of them:
--
--   "ellipsoid" + "radial"     A POINT RELEASE. Every particle moves outward
--                              along its own radius, reaching Ma * V_A0 at the
--                              surface (a homologous expansion). With the three
--                              semi-axes equal this is the isotropic sphere:
--                              a laser-irradiated target, an explosive or
--                              evaporative injection into a magnetized ambient
--                              (the ionospheric barium and lithium releases),
--                              the debris of a high-altitude explosion. It
--                              carves a diamagnetic cavity and is stopped by the
--                              ambient field and the ambient mass it sweeps up,
--                              which is what Rb/Rb1/Rg and Delta measure in
--                              physics.lua. With unequal semi-axes it is the
--                              anisotropic release -- a plume elongated along
--                              the target normal, a debris cloud flattened
--                              across B -- expanding faster on its long axis in
--                              the same proportion.
--
--   "ellipsoid" + "directed"   A PLASMOID: a compact blob of plasma carried
--                              through the ambient as a body at Ma * V_A0 along
--                              `axis`, rather than blown apart from a point. A
--                              coronal-mass-ejection core, a magnetized blob
--                              launched at an obstacle, a finite ion cloud
--                              injected with a drift.
--
--   "cone" + "directed"        A JET: a collimated stream filling a truncated
--                              cone about `axis`, its cross-section scaling from
--                              the declared semi-axes at the base to
--                              `cone_tip_ratio` times them at the tip. With the
--                              ratio at its default 1.0 the cone IS a cylinder,
--                              the ordinary straight beam: a plasma gun or
--                              injector firing along an axis, an ion beam
--                              streaming along B, a solar-wind stream arriving
--                              at an obstacle. With a ratio above 1 it is the
--                              flaring jet of a nozzle, a stellar or accretion
--                              jet with an opening angle; below 1, a converging
--                              or focused beam. Its instabilities are the
--                              ion/ion beam family (see
--                              sim/tasks/04_VERIFICATION/ION_BEAM_RESONANT for
--                              the resonant one), not the cavity expansion of a
--                              release, and Rb -- an expansion radius -- does
--                              not size it.
--
--   "cone" + "radial"          A NOZZLE PLUME: plasma leaving an apex and
--                              filling the cone as it goes, each particle
--                              moving along its own ray rather than parallel to
--                              the axis. This is the expansion of a released
--                              plasma restricted to a solid angle -- a vented or
--                              collimated release, an exhaust plume. It is also
--                              how a beam with an OPENING ANGLE is stated: the
--                              divergence is the flare of the region itself, so
--                              the shape and the velocities cannot disagree
--                              about it, and a straight beam that spreads is a
--                              cone whose `cone_tip_ratio` is just above 1
--                              rather than a cylinder handed a transverse
--                              velocity.
--
-- Not expressible here, and deliberately so, until a case needs one: a HOLLOW
-- SHELL (a release whose interior has already emptied, as in a blast wave), a
-- RING or torus (an annular beam, a ring current), a SLAB or sheet spanning the
-- box (a current sheet, a layered boundary), and CONTINUOUS INJECTION through a
-- wall rather than an initial region -- the last of which is not a geometry at
-- all but a boundary condition, and is how the background inflow already works.
--
-- All beams are the same KIND of population and hence the same role: they
-- declare the same fields below and the library derives the same interaction
-- scales for them. Composition is orthogonal to shape and aiming alike -- a beam
-- of any ion species (`mi`/`Z`) can be any of them, and heavy ions are the usual
-- case for a release experiment.
--
-- Additional config fields recognized only on role="beam" groups.
P.CONFIG_SCHEMA_BEAM = {
    { name = "particles_num",    required = true },  -- physical ions in the beam
    { name = "Ma",               required = true },  -- initial speed / V_A0

    -- The three characteristic sizes of the region the beam occupies, one per
    -- axis, in cm. Each is a HALF-size measured from the center -- a semi-axis,
    -- not a full extent -- so a sphere of radius R is Rx = Ry = Rz = R, and a
    -- jet along z is a transverse radius in Rx = Ry and a HALF-LENGTH in Rz.
    --
    -- Three sizes rather than one radius because a beam is not in general
    -- isotropic: a jet is long and thin along its axis, a release elongated
    -- along the target normal is not a sphere either. Three equal ones are how a
    -- case says it means the isotropic release, and the placement code takes
    -- that as the exact spherical special case rather than as an ellipsoid that
    -- happens to be round.
    --
    -- Stated in cm, like every other physical quantity a case declares (the
    -- ambient field in Gauss, the background density per cm^3, the mesh step
    -- itself), and NOT as a multiple of the cell size h. A size in cells makes
    -- the physical beam a product of two numbers, so refining the mesh would
    -- silently shrink the beam and a resolution scan would stop being one.
    { name = "Rx",               required = true },
    { name = "Ry",               required = true },
    { name = "Rz",               required = true },

    -- Where the velocities point inside that region -- see the block above.
    --   "radial"   homologous expansion: each particle moves outward along its
    --              own radius, at Ma * V_A0 on the surface and proportionally
    --              less inside. A release.
    --   "directed" one bulk velocity Ma * V_A0 along `axis`, shared by every
    --              particle. A jet.
    { name = "motion",           default = "radial" },

    -- "x" | "y" | "z", each optionally signed: "-x" | "-y" | "-z". The axis of a
    -- cone -- the one whose semi-axis is its half-LENGTH while the other two
    -- size its cross-section -- and the direction of "directed" motion. A cone
    -- launched across its own axis is not supported: one axis serves both.
    --
    -- The sign is what makes two beams face each other. It belongs here and not
    -- on a negative `Ma`, which is a Mach number and has no sign to give: the
    -- speed itself is what fixes the beam's braking radii, its initial energy
    -- and the time step. A signed axis leaves all of those alone and changes
    -- only where the beam is pointed -- and, for a cone, which way it flares.
    { name = "axis",             default = "z" },

    -- geometry = "cone" only. The cross-section at the tip, as a multiple of the
    -- declared semi-axes at the base: 1.0 (the default) is a cylinder, above 1 a
    -- flaring cone, below 1 a converging one. A true apex is `cone_tip_ratio = 0`.
    { name = "cone_tip_ratio",   default = 1.0 },

    -- Replace the sharp beam boundary with a linear taper of `soft_edge_width_h`
    -- CELLS, from full density that far inside the surface to zero on it -- one
    -- of the remedies against the m=4 front instability. A width in cells and
    -- not in cm because the defect it treats is a mesh artifact: what matters is
    -- how many cells the density ramp is spread over. By default tapering
    -- removes particles, lowering the mean density; `preserve_core_density`
    -- compensates by raising the core instead, keeping the total ion count.
    { name = "soft_edge_enabled",              default = false },
    { name = "soft_edge_width_h",              default = 1.0 },
    { name = "soft_edge_preserve_core_density", default = false },

    -- Deliberately imprint an azimuthal density perturbation of mode number
    -- `mode_seed_number` and relative amplitude `mode_seed_amplitude` at
    -- `mode_seed_phase`, to test whether the front amplifies a mode that was put
    -- there on purpose. The mode number must be EVEN: placement mirrors octants,
    -- which an odd mode does not survive.
    { name = "mode_seed_enabled",              default = false },
    { name = "mode_seed_amplitude",            default = 0.0 },
    { name = "mode_seed_number",               default = 4 },
    { name = "mode_seed_phase",                default = 0.0 },

    -- {x=,y=,z=} in CELLS: displace the whole population off the box center by a
    -- sub-cell amount. In cells because that is the whole point of the field --
    -- it moves the configuration relative to the Cartesian mesh, without
    -- changing its size, density, speed or particle count, and asks whether a
    -- feature follows the beam or the grid.
    { name = "center_shift_h",                 default = nil },
}

-- Additional config fields recognized only on role="background" groups.
P.CONFIG_SCHEMA_BACKGROUND = {
    { name = "density",          required = true },  -- physical ions per cm^3
    { name = "flow_Ma",          default = nil },  -- {x=,y=,z=}; nil -> {0,0,0}
}

local function known_set(schema)
    local known = {}
    for _, field in ipairs(schema) do known[field.name] = true end
    return known
end

local function validate_against(tbl, schema, label)
    for _, field in ipairs(schema) do
        if field.required and tbl[field.name] == nil then
            print(string.format(
                "WARNING: %s field '%s' is required but missing", label, field.name))
        end
        if tbl[field.name] == nil and field.default ~= nil then
            tbl[field.name] = field.default
        end
    end
end

-- Unrecognized keys found so far in this P.validate() call. Collected instead
-- of raised on the spot so that one run names every one of them: a case author
-- who misspelled two fields should not have to run twice to learn that.
local unknown_fields = {}

local function collect_unknown(tbl, known, label)
    for k, _ in pairs(tbl) do
        if not known[k] then
            unknown_fields[#unknown_fields + 1] =
                string.format("%s field '%s'", label, tostring(k))
        end
    end
end

local function merged_known(common, specific)
    local known = known_set(specific)
    for k, _ in pairs(known_set(common)) do known[k] = true end
    return known
end

-- `B0` is the one field whose VALUE has structure the generic loop above
-- cannot check: a bare number reads as a field of that magnitude along an
-- unspecified axis, which is exactly the ambiguity the vector removes.
local function validate_B0(B0)
    if type(B0) ~= "table" then
        print("WARNING: state.magnetic_field.B0 must be the field VECTOR "
              .. "{ x = , y = , z = } in Gauss, got " .. type(B0))
        return
    end
    for _, axis in ipairs({ "x", "y", "z" }) do
        if type(B0[axis]) ~= "number" then
            print(string.format(
                "WARNING: state.magnetic_field.B0.%s must be a number, got %s",
                axis, type(B0[axis])))
        end
    end
end

-- A coil list is checked as hard as B0 is: a missing radius or current would
-- otherwise surface as a NaN field in every cell, not as a named omission.
local function validate_coils(coils)
    if type(coils) ~= "table" or #coils == 0 then
        error("state.magnetic_field.coils must be a non-empty list of "
              .. "{ z = , radius = , current = }", 0)
    end
    for i, coil in ipairs(coils) do
        for _, key in ipairs({ "z", "radius", "current" }) do
            if type(coil[key]) ~= "number" then
                error(string.format("state.magnetic_field.coils[%d].%s must be a number, got %s",
                                    i, key, type(coil[key])), 0)
            end
        end
        if coil.radius <= 0.0 then
            error(string.format("state.magnetic_field.coils[%d].radius = %g must be positive",
                                i, coil.radius), 0)
        end
    end
end

local function validate_magnetic_field(state)
    local field = state.magnetic_field
    if field == nil then return end  -- already reported by the required-field pass

    local label = "state.magnetic_field"
    if type(field) ~= "table" then
        print(string.format("WARNING: %s must be a table, got %s", label, type(field)))
        return
    end

    validate_against(field, P.FIELD_SCHEMA_COMMON, label)
    local shape_schema = P.FIELD_SCHEMA_BY_SHAPE[field.shape]
    if shape_schema == nil then
        print(string.format("WARNING: %s has unrecognized shape '%s'",
                            label, tostring(field.shape)))
        return
    end

    validate_against(field, shape_schema, label)
    collect_unknown(field, merged_known(P.FIELD_SCHEMA_COMMON, shape_schema), label)
    if field.shape == "uniform" and field.B0 ~= nil then validate_B0(field.B0) end
    if field.shape == "coils" and field.coils ~= nil then validate_coils(field.coils) end
end

local KNOWN_TOP = known_set(P.SCHEMA)
local KNOWN_GROUP = known_set(P.GROUP_SCHEMA)
local KNOWN_CONFIG_BEAM = merged_known(P.CONFIG_SCHEMA_COMMON, P.CONFIG_SCHEMA_BEAM)
local KNOWN_CONFIG_BACKGROUND = merged_known(P.CONFIG_SCHEMA_COMMON, P.CONFIG_SCHEMA_BACKGROUND)

-- The fields whose VALUE is drawn from a fixed vocabulary. A typo in one of
-- them ("elipsoid", "dircted") would otherwise pass every check above and only
-- surface far downstream, as a missing placement function or as a beam that
-- silently expands instead of streaming.
local function warn_enum(tbl, field, allowed, label)
    local value = tbl[field]
    if value == nil then return end
    for _, ok in ipairs(allowed) do
        if value == ok then return end
    end
    print(string.format("WARNING: %s field '%s' is '%s', expected one of: %s",
                        label, field, tostring(value), table.concat(allowed, ", ")))
end

local function validate_group(group, index)
    local label = string.format("group #%d (%s)", index, tostring(group.name or "?"))
    validate_against(group, P.GROUP_SCHEMA, label)
    collect_unknown(group, KNOWN_GROUP, label)
    warn_enum(group, "macro_packing", { "lattice", "shells" }, label)

    -- Warn rather than raise on a missing config so the per-field warnings
    -- below still run and report everything at once, instead of the case
    -- author fixing one omission per run.
    if group.config == nil then group.config = {} end
    local config = group.config
    local config_label = label .. " config"
    validate_against(config, P.CONFIG_SCHEMA_COMMON, config_label)

    if group.role == "beam" then
        validate_against(config, P.CONFIG_SCHEMA_BEAM, config_label)
        collect_unknown(config, KNOWN_CONFIG_BEAM, config_label)
        warn_enum(config, "geometry", { "ellipsoid", "cone" }, config_label)
        warn_enum(config, "motion",   { "radial", "directed" }, config_label)
        warn_enum(config, "axis",     { "x", "y", "z", "-x", "-y", "-z" }, config_label)
    elseif group.role == "background" then
        validate_against(config, P.CONFIG_SCHEMA_BACKGROUND, config_label)
        collect_unknown(config, KNOWN_CONFIG_BACKGROUND, config_label)
        warn_enum(config, "geometry", { "uniform_lattice" }, config_label)
        if config.flow_Ma == nil then
            config.flow_Ma = { x = 0.0, y = 0.0, z = 0.0 }
        end
    else
        print(string.format(
            "WARNING: %s has unrecognized role '%s' (expected 'beam' or 'background')",
            label, tostring(group.role)))
    end
end

-- The four names a deck used for Ohm's law before `ohm_law` replaced them,
-- each paired with the field it now belongs to. A deck written against the
-- older library states them, and every one of them is a name this schema no
-- longer knows, so without this translation such a deck would stop on
-- "unrecognized field" -- a message that says the deck is wrong rather than
-- that it is old. Translating them instead keeps the runs of series 37-43
-- reproducible from their own decks.
local RETIRED_OHM_FIELDS = {
    ohm_edge_adjoint_enabled     = "ohm_law",
    ohm_pair_midpoint_enabled    = "ohm_law",
    ohm_edge_interpolation_order = "ohm_experimental_interpolation_order",
    ohm_edge_density_split_enabled = "ohm_experimental_density_split",
}

-- Rewrites retired fields in place. Without an explicit law, omitted legacy
-- flags keep their old false defaults. With an explicit law, each stated flag
-- must agree with that law; an omitted flag adds no second requirement. In
-- particular, a lone pair=false must never silently disappear under Pair.
local function translate_retired_ohm_fields(state)
    local stated = {}
    for retired in pairs(RETIRED_OHM_FIELDS) do
        if state[retired] ~= nil then stated[#stated + 1] = retired end
    end
    if #stated == 0 then return end
    table.sort(stated)

    local adjoint, pair = state.ohm_edge_adjoint_enabled, state.ohm_pair_midpoint_enabled
    for _, name in ipairs({ "ohm_edge_adjoint_enabled", "ohm_pair_midpoint_enabled",
                            "ohm_edge_density_split_enabled" }) do
        if state[name] ~= nil and type(state[name]) ~= "boolean" then
            error(string.format(
                "state.%s is the retired name of an on/off flag, so it can only be true or false; "
                .. "this deck gives %s. Write the run as state.%s instead.",
                name, tostring(state[name]), RETIRED_OHM_FIELDS[name]), 0)
        end
    end
    local names = { [OhmLaw.Standard] = "OhmLaw.Standard", [OhmLaw.AdjointA2] = "OhmLaw.AdjointA2",
                    [OhmLaw.Pair] = "OhmLaw.Pair" }
    local law = state.ohm_law
    if law ~= nil then
        -- Do not infer a replacement for an invalid explicit law. The common
        -- law validator below must reject it, even when legacy fields exist.
        if names[law] == nil then return end
        local expected = {
            ohm_edge_adjoint_enabled = law ~= OhmLaw.Standard,
            ohm_pair_midpoint_enabled = law == OhmLaw.Pair,
        }
        for _, name in ipairs({ "ohm_edge_adjoint_enabled", "ohm_pair_midpoint_enabled" }) do
            if state[name] ~= nil and state[name] ~= expected[name] then
                error(string.format(
                    "This deck states Ohm's law twice and the two statements disagree: "
                    .. "state.%s = %s, while state.ohm_law = %s requires %s. "
                    .. "Leave one consistent specification of the operator.",
                    name, tostring(state[name]), names[law], tostring(expected[name])), 0)
            end
        end
    elseif pair and not adjoint then
        error("This deck sets state.ohm_pair_midpoint_enabled = true together with "
            .. "state.ohm_edge_adjoint_enabled false or omitted (its old default was false). "
            .. "The old operator required both flags true. Write state.ohm_law = OhmLaw.Pair "
            .. "without the retired flags if the pair operator is intended.", 0)
    else
        state.ohm_law = (pair and OhmLaw.Pair)
            or (adjoint and OhmLaw.AdjointA2) or OhmLaw.Standard
    end
    for _, retired in ipairs({ "ohm_edge_interpolation_order", "ohm_edge_density_split_enabled" }) do
        local current = RETIRED_OHM_FIELDS[retired]
        if state[retired] ~= nil then
            if state[current] ~= nil and state[current] ~= state[retired] then
                error(string.format(
                    "This deck states the same experimental variant twice and the two disagree: "
                    .. "state.%s says %s, state.%s says %s. Delete the retired name.",
                    retired, tostring(state[retired]), current, tostring(state[current])), 0)
            end
            state[current] = state[retired]
        end
    end
    for retired in pairs(RETIRED_OHM_FIELDS) do state[retired] = nil end
    print(string.format(
        "NOTE: this deck names Ohm's law by its retired fields (%s). They were read as "
        .. "state.ohm_law = %s, which is the operator the run uses and the one written to "
        .. "lua_params.txt.", table.concat(stated, ", "), names[state.ohm_law] or "OhmLaw.Standard"))
end

-- Validates `state` in place: fills in defaults and reports every problem of
-- one run at once, at all three levels (top-level scenario, group identity,
-- group.config). A missing required field or a value outside its vocabulary is
-- a warning; an unrecognized field raises at the end, after everything else has
-- been said -- see the block comment at the top of this file.
function P.validate(state)
    unknown_fields = {}

    require("resistive_closure").validate_input(state)
    translate_retired_ohm_fields(state)
    validate_against(state, P.SCHEMA, "state")
    collect_unknown(state, KNOWN_TOP, "state")
    validate_magnetic_field(state)

    -- The law is ONE value, so what used to be eight rules over four flags is
    -- four rules: the value is a law, each experimental variant belongs to the
    -- law it varies, and the two variants exclude each other. The engine
    -- repeats these in validate_ohm_edge_adjoint_parameters so a script that
    -- writes pic_parameters directly meets them too; here they are caught
    -- before the grid is allocated, with the state field named, and with the
    -- reason the combination cannot be run rather than the rule alone -- a
    -- refusal a case author cannot act on is a refusal they will work around.
    if state.ohm_law ~= nil and state.ohm_law ~= OhmLaw.Standard
        and state.ohm_law ~= OhmLaw.AdjointA2 and state.ohm_law ~= OhmLaw.Pair then
        error(string.format(
            "state.ohm_law selects which spatial form of Ohm's law the run uses, and the solver "
            .. "has three: OhmLaw.Standard (the production operator), OhmLaw.AdjointA2 or "
            .. "OhmLaw.Pair. This deck gives %s, which names none of them.",
            tostring(state.ohm_law)), 0)
    end
    local experimental_law_ok = state.ohm_law == OhmLaw.AdjointA2
    if state.ohm_experimental_interpolation_order ~= 2
        and state.ohm_experimental_interpolation_order ~= 4
        and not (state.ohm_experimental_interpolation_order == 10 and state.ohm_experimental_compatible_curl) then
        error(string.format(
            "state.ohm_experimental_interpolation_order selects 2 or 4 for the existing paired "
            .. "laws; order 10 is reserved for ohm_experimental_compatible_curl. This deck asks "
            .. "for %s, for which no stencil exists.",
            tostring(state.ohm_experimental_interpolation_order)), 0)
    end
    if state.ohm_experimental_interpolation_order == 4
        and not experimental_law_ok and state.ohm_law ~= OhmLaw.Pair then
        error("The experimental order 4 transfer requires OhmLaw.AdjointA2 or OhmLaw.Pair. "
            .. "For Pair it selects the fourth-order shared midpoint reconstruction. "
            .. "Standard has no paired transfer to reweight.", 0)
    end
    if type(state.ohm_experimental_density_split) ~= "boolean" then
        error(string.format(
            "state.ohm_experimental_density_split turns the symmetric face-density normalization "
            .. "on or off, so it can only be true or false; this deck gives %s.",
            tostring(state.ohm_experimental_density_split)), 0)
    end
    if type(state.ohm_pair_axial_isotropy) ~= "boolean" then
        error(string.format(
            "state.ohm_pair_axial_isotropy turns the axial weights of the pair coefficient "
            .. "on or off, so it can only be true or false; this deck gives %s.",
            tostring(state.ohm_pair_axial_isotropy)), 0)
    end
    if state.ohm_pair_axial_isotropy
        and (state.ohm_law ~= OhmLaw.Pair or state.ohm_experimental_interpolation_order ~= 2
             or state.ohm_experimental_spectral_correction or state.ohm_experimental_compatible_curl) then
        error("state.ohm_pair_axial_isotropy adds axial weights to B in the shared coefficient "
            .. "of the second-order face pair, so it requires state.ohm_law = OhmLaw.Pair with "
            .. "state.ohm_experimental_interpolation_order = 2. Standard and AdjointA2 have no "
            .. "face pair, and the order 4, spectral and compatible-curl variants build their "
            .. "coefficient by other reconstructions.", 0)
    end
    if state.ohm_experimental_density_split and not experimental_law_ok then
        error("The symmetric face-density normalization is a variant of the adjoint A2 stencil -- "
            .. "it changes how that paired transfer divides by density -- so it can only be asked "
            .. "for together with state.ohm_law = OhmLaw.AdjointA2. Under OhmLaw.Standard there "
            .. "is no paired transfer to normalize, and OhmLaw.Pair already shares one density "
            .. "between the two coupled components.", 0)
    end
    if state.ohm_experimental_density_split
        and state.ohm_experimental_interpolation_order == 4 then
        error("The symmetric face-density normalization and the order 4 interpolation both rewrite "
            .. "the weights of the same paired transfer, and the solver has no branch that applies "
            .. "one on top of the other, so a deck asking for both would run neither as it reads. "
            .. "Each was measured on its own; ask for one of them.", 0)
    end

    if type(state.ohm_experimental_compatible_curl) ~= "boolean" then
        error("state.ohm_experimental_compatible_curl must be boolean", 0)
    end
    if state.ohm_experimental_compatible_curl then
        if state.ohm_law ~= OhmLaw.Pair or state.ohm_experimental_interpolation_order ~= 10
            or state.ohm_spectral_periodic_axes ~= 7 or state.ohm_experimental_spectral_correction
            or state.ohm_experimental_density_split then
            error("Compatible Hall curl requires Pair/order10, all three periodic axes and no other Ohm correction", 0)
        end
        if state.magnetic_field_alg ~= MagneticFieldAlg.FDTD or state.electrons ~= "cold"
            or state.isotropic_curl_enabled or (state.curl_grid_filter_strength or 0) ~= 0
            or state.ohm_face_B_isotropic_enabled or state.use_filtering
            or (state.resistivity or 0) ~= 0 or (state.kappa_friction or 0) ~= 0
            or (state.hyper_resistivity or 0) ~= 0 or state.save_energy_budget then
            error("Compatible Hall curl requires cold FDTD, zero dissipation, no filters, and the legacy energy ledger disabled", 0)
        end
    end
    if type(state.ohm_experimental_spectral_correction) ~= "boolean" then
        error("state.ohm_experimental_spectral_correction must be boolean", 0)
    end
    local axes = state.ohm_spectral_periodic_axes
    if type(axes) ~= "number" or axes ~= math.floor(axes) or axes < 0 or axes > 7 then
        error("state.ohm_spectral_periodic_axes must be an integer bit mask 0..7", 0)
    end
    if state.ohm_experimental_spectral_correction then
        if state.ohm_law ~= OhmLaw.Pair or state.ohm_experimental_interpolation_order ~= 4 then
            error("Hall spectral correction requires OhmLaw.Pair with interpolation order 4", 0)
        end
        if state.magnetic_field_alg ~= MagneticFieldAlg.FDTD or state.isotropic_curl_enabled
            or (state.curl_grid_filter_strength or 0) ~= 0 or state.ohm_face_B_isotropic_enabled then
            error("Hall spectral correction requires ordinary FDTD Yee curls and no curl/face-B filters", 0)
        end
    elseif axes ~= 0 and not state.ohm_experimental_compatible_curl then
        error("state.ohm_spectral_periodic_axes requires ohm_experimental_spectral_correction", 0)
    end

    warn_enum(state, "electrons", { "cold", "thermal", "isothermal" }, "state")
    if (state.electrons == "isothermal") ~= (state.electron_temperature_eV ~= nil) then
        error("groups/state_schema.lua: electron_temperature_eV is stated exactly when electrons = \"isothermal\"", 0)
    end
    if state.electrons == "isothermal" and not (state.electron_temperature_eV > 0.0) then
        error("groups/state_schema.lua: electron_temperature_eV must be positive", 0)
    end
    warn_enum(state, "density_floor_rule", { "min_density", "local_cfl" },
              "state")

    -- An error, not a warning: two of these are a contradiction (which one is
    -- the grid?), none leaves the step unstated, and either way every derived
    -- scale downstream is meaningless.
    local stated = {}
    for _, name in ipairs(GRID_STEP_FIELDS) do
        if state[name] ~= nil then stated[#stated + 1] = name end
    end
    if #stated ~= 1 then
        error(string.format(
            "groups/state_schema.lua: state must state the grid step exactly "
            .. "one way (%s), found %d: %s",
            table.concat(GRID_STEP_FIELDS, ", "), #stated,
            (#stated > 0) and table.concat(stated, ", ") or "none"), 0)
    end

    local groups = state.groups or {}
    local background_count = 0
    for i, group in ipairs(groups) do
        validate_group(group, i)
        if group.role == "background" then background_count = background_count + 1 end
    end
    if background_count ~= 1 then
        print(string.format(
            "WARNING: state.groups must contain exactly one role=\"background\" group, found %d",
            background_count))
    end

    if #unknown_fields > 0 then
        -- Sorted because `pairs` visits a table in whatever order it likes, and
        -- the same case should not name its typos differently on each run.
        table.sort(unknown_fields)
        error(string.format(
            "groups/state_schema.lua: nothing in sim/lib/groups reads:\n    %s\n"
            .. "Either the name is misspelled, or it is a setting this library "
            .. "does not have -- in both cases the run would ignore what the case "
            .. "says. The names it does read are listed in groups/state_schema.lua.",
            table.concat(unknown_fields, "\n    ")), 0)
    end

    return state
end

-- ----------------------------------------------------------------------------
-- Group lookup helpers, shared by physics/init_particles/init_field/diag/
-- callbacks/bound_cond/applicability -- the single place that knows how to
-- find "the" background group vs. "all" beams, so no module re-derives
-- this search on its own.
-- ----------------------------------------------------------------------------

-- The ambient field as (vector, magnitude): the one number every derived plasma
-- quantity needs, read the same way whatever the shape. A uniform field states
-- it as the vector it is; a dipole states a magnitude at its own reference
-- point, and the vector is that magnitude along z -- the axis every dipole here
-- is built about, and the field the inflow boundary injects.
function P.ambient_field(state)
    local field = state.magnetic_field
    -- A shape that states its ambient field separately from its structure is
    -- read from that statement: for a body in a wind the ambient field is the
    -- wind's, and the body's surface field is not something any plasma in the
    -- box is at rest in.
    if field.shape == "uniform" or field.shape == "planet_dipole_imf" then
        local B0 = field.B0
        return B0, math.sqrt(B0.x*B0.x + B0.y*B0.y + B0.z*B0.z)
    end
    if field.shape == "coils" then
        -- The field the released plasma starts in: the coils' own field at the
        -- anchor, which lies on their common axis and so is purely axial.
        local _, _, Bz = require("em_field").coils_field_at(field.coils, 0.0, 0.0, 0.0, 0.0)
        return { x = 0.0, y = 0.0, z = Bz }, math.abs(Bz)
    end
    return { x = 0.0, y = 0.0, z = field.B_ref }, math.abs(field.B_ref)
end

-- The strongest field the PLASMA can find itself in -- a different question
-- from the ambient field above, and the one the time step has to answer. The
-- plasma's own scales (V_A0, RL, Rb, the Mach number) are built from the field
-- it streams through, but the gyration the integrator has to resolve is the
-- fastest one anywhere it can go, and near a magnetized body that is the
-- surface field, larger by the whole dipole contrast. Sizing tau from the
-- ambient field there leaves Wci*tau >> 1 at the body and the run dies on the
-- first step.
--
-- The other dipole shapes deliberately still return the ambient value, so
-- their time step is sized exactly as it always was. Each of them also puts a
-- strong field inside the box -- B_ref*Bratio for dipole_pole and
-- dipole_equator, an unbounded 1/r^3 for planet_dipole and
-- center_magnetic_dipole_field -- and so each needs a bound of its own here;
-- giving them one silently would change the cost and the meaning of every case
-- file that uses them, which is a decision for whoever re-runs those cases.
function P.peak_field(state)
    local field = state.magnetic_field
    if field.shape == "planet_dipole_imf" then
        -- The wind reaches the body along the cusps, where the dipole is at its
        -- polar surface value of twice the equatorial B_ref; the ambient field
        -- adds to it at most linearly and is negligible against it.
        return 2.0 * math.abs(field.B_ref)
    end
    if field.shape == "coils" then
        -- The strongest field outside the coils is on the surface of a wire
        -- tube, and the plasma reaches it: the nozzle exists to turn the
        -- plasma there. Sampled around every wire, eight directions each; the
        -- other coils' contribution is included.
        local ef = require("em_field")
        local a = field.wire_radius_h * state.h
        local B_peak = 0.0
        for _, coil in ipairs(field.coils) do
            for n = 0, 7 do
                local phi = n * math.pi / 4.0
                local rho = coil.radius + 1.0001 * a * math.cos(phi)
                local z   = coil.z      + 1.0001 * a * math.sin(phi)
                local Bx, By, Bz = ef.coils_field_at(field.coils, a, rho, 0.0, z)
                B_peak = math.max(B_peak, math.sqrt(Bx*Bx + By*By + Bz*Bz))
            end
        end
        return B_peak
    end
    local _, B0_abs = P.ambient_field(state)
    return B0_abs
end

-- Where the absorptive body stands, or nil in a case that has none. Two readers
-- need one answer to this. groups/init_field.lua builds the field around the
-- body, and groups/diag.lua leaves the body out of the field energy sums --
-- there is no plasma inside it, and the field there is a construction that
-- exists to keep the body's own magnetization current away from the plasma (see
-- em_field.planet_dipole_imf) rather than a field anything is in. Counted in, it
-- outweighs the rest of the grid by orders of magnitude and W_mf stops meaning
-- anything at all.
--
-- planet_dipole also puts an absorptive body in the box and is deliberately not
-- reported here. Its interior is a bare 1/r^3, so its magnetic energy has always
-- been the central cell and little else; correcting that would change the
-- diagnostics of every case that uses the shape, which is a decision for whoever
-- re-runs those cases.
function P.field_body(state)
    local field = state.magnetic_field
    if field == nil or field.shape ~= "planet_dipole_imf" then return nil end
    -- The same anchor rule groups/init_field.lua places the field by: the first
    -- beam when there is one, the box center when there is not.
    local beams  = P.groups_by_role(state, "beam")
    local anchor = beams[1]
                   or { x = state.center_x, y = state.center_y, z = state.center_z }
    return { x = anchor.x, y = anchor.y, z = anchor.z,
             R = field.planet_radius_h * state.h }
end

function P.groups_by_role(state, role)
    local result = {}
    for _, group in ipairs(state.groups) do
        if group.role == role then result[#result + 1] = group end
    end
    return result
end

-- Exactly one group is expected to have this role (currently only
-- role="background" is a singleton); errors loudly if that invariant is
-- violated, since every physics formula downstream assumes a single
-- background plasma.
function P.group_by_role(state, role)
    local matches = P.groups_by_role(state, role)
    if #matches ~= 1 then
        error(string.format(
            "expected exactly one group with role='%s', found %d", role, #matches))
    end
    return matches[1]
end

function P.group_by_name(state, name)
    for _, group in ipairs(state.groups) do
        if group.name == name then return group end
    end
    return nil
end

return P
