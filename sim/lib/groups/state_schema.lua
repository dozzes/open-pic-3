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

-- Top-level scenario fields: everything that describes the run as a whole
-- rather than one particle population (see the group schemas below).
P.SCHEMA = {
    { name = "case_name",              required = true },
    { name = "groups",                 required = true },

    -- The ambient magnetic field, as its own block -- see P.FIELD_SCHEMA_*.
    { name = "magnetic_field",         required = true },

    { name = "magnetic_field_alg",     required = true },

    -- Which electron closure the run uses -- see the block comment below.
    { name = "electrons",              required = true },

    -- THE GRID STEP, stated in exactly one of three ways -- see the block
    -- comment below.
    { name = "h",                             default = nil },
    { name = "h_over_di",                     default = nil },
    { name = "h_over_RL",                     default = nil },

    -- HOW LONG THE RUN LASTS, and the mesh for the cases that state one -- see
    -- the block comment below. The duration is required, but checked in
    -- physics.build_domain(), since the case can only state it after
    -- physics.derive_scales() has run, i.e. after this validation.
    { name = "braking_times",                 default = nil },
    { name = "duration",                      default = nil },
    { name = "nodes_x",                       default = nil },
    { name = "nodes_y",                       default = nil },
    { name = "nodes_z",                       default = nil },

    { name = "pstd_quick_test_steps",         default = nil },

    { name = "tau_factor",                    default = 0.2 },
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

    { name = "Spitzer_eta_floor_mult",        default = nil },
    { name = "Spitzer_Te_ref",                default = nil },
    { name = "isotropic_curl_enabled",        default = nil },
    -- The transverse smoothing weight g of that curl. Only the engine default,
    -- 1/24, cancels the anisotropic term; a case names another value to scan
    -- how much of what it sees is the solver's anisotropy. Ignored unless
    -- isotropic_curl_enabled is true, since g = 0 is that flag off.
    { name = "isotropic_curl_weight",         default = nil },
    { name = "kappa_friction",                default = nil },
    { name = "kappa_B_ref",                   default = nil },
    { name = "hyper_resistivity",             default = nil },
    { name = "resistivity",                   default = nil },
    { name = "random_seed",                   default = nil },
    { name = "verbosity_level",               default = nil },
    { name = "save_particle_diagnostics",     default = nil },
    { name = "save_time_steps",               default = 10 },
    { name = "electron_thermal_conductivity", default = nil },
    { name = "__is_state_table",              default = nil },
}

-- THE ELECTRONS are a massless fluid rather than a particle group, so the case
-- does not describe them the way it describes the ion populations; it names the
-- closure they are carried with:
--
--   electrons = "cold"     no electron pressure, Te held at zero -- the field
--                          is then advanced by the ion motion alone
--   electrons = "thermal"  a 1 eV electron fluid with the Spitzer resistivity
--                          and the electron pressure gradient that go with it
--
-- A run always has electrons and always needs a closure for them, so this is a
-- choice OF a model rather than the switching on of a feature. Whether the
-- thermal knobs below (electron_thermal_conductivity, Spitzer_*,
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
-- |B0| for a uniform field, B_ref for a dipole.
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

-- Validates `state` in place: fills in defaults and reports every problem of
-- one run at once, at all three levels (top-level scenario, group identity,
-- group.config). A missing required field or a value outside its vocabulary is
-- a warning; an unrecognized field raises at the end, after everything else has
-- been said -- see the block comment at the top of this file.
function P.validate(state)
    unknown_fields = {}

    validate_against(state, P.SCHEMA, "state")
    collect_unknown(state, KNOWN_TOP, "state")
    validate_magnetic_field(state)

    warn_enum(state, "electrons", { "cold", "thermal" }, "state")

    local stated = {}
    for _, name in ipairs(GRID_STEP_FIELDS) do
        if state[name] ~= nil then stated[#stated + 1] = name end
    end
    if #stated ~= 1 then
        print(string.format(
            "WARNING: state must state the grid step exactly one way (%s), found %d: %s",
            table.concat(GRID_STEP_FIELDS, ", "), #stated,
            (#stated > 0) and table.concat(stated, ", ") or "none"))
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
