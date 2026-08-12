-- groups/physics.lua -- Plasma physics derivation, generalized over state.groups[].
--
-- The "beam vs. background" distinction is expressed via group.role instead
-- of a hardcoded cloud_*/backgr_* pair. For the single-beam +
-- single-background-group case every derived number here matches the
-- verification case in sim/tasks/09_DENSE_CLOUD/MA5_D2_UNIF_COLD_H0P2D_SHORT
-- (see project memory sim-lib-groups-design for the confirmed diff).
--
-- Derived per-group quantities are written directly onto each group's own
-- table in state.groups (group.v_max, group.RL, group.Rb, ...) rather than
-- under a name-prefixed state field, since there is no longer a fixed name
-- ("cloud"/"backgr") to prefix with. Aggregates that need a single number
-- across all groups (Wci_max, V_domain_max, the case's Tt) still live on
-- `state` directly.

local P = {}
local schema = require("state_schema")

function P.alfven_speed(B, density, mi)
    return B / math.sqrt(4 * math.pi * density * mi)
end

function P.ion_plasma_frequency(Z, density, mi)
    local cgs = require("cgs")
    return Z * cgs.e * 2 * math.sqrt(math.pi * density / mi)
end

function P.ion_cyclotron_frequency(Z, B, mi)
    local cgs = require("cgs")
    return Z * cgs.e * B / (mi * cgs.c)
end

local function max_over(list, fn)
    local m = -math.huge
    for _, item in ipairs(list) do
        local v = fn(item)
        if v > m then m = v end
    end
    return m
end

local function min_over(list, fn)
    local m = math.huge
    for _, item in ipairs(list) do
        local v = fn(item)
        if v < m then m = v end
    end
    return m
end

-- Turn the box length and the run duration the case states into the node and
-- step counts the engine takes. These are unit conversions and nothing more:
-- WHICH multiple of WHICH scale a case wants for its box and its run is the
-- case's own statement, not something this library interprets (see
-- state_schema.lua). Node counts come out odd, so that the box has a center
-- node to place a group on.
local function odd(nodes)
    if nodes % 2 == 0 then return nodes + 1 end
    return nodes
end

-- Box whose side IS `length`, to the nearest cell -- the +1 is the fencepost.
-- Rounding to the nearest cell rather than up means the box the engine builds
-- can fall short of the asked-for length by up to half a cell, which is below
-- the resolution of anything the box is asked to hold.
local function nodes_for_length(h, length)
    return odd(math.floor(length / h + 0.5) + 1)
end

-- Phase 1: everything that does not depend on how big the box is or how long
-- the run lasts. Validates `state`, then derives the plasma scales the case
-- needs in order to state those two numbers -- `h`, `tau`, `Tt`,
-- `V_domain_max`, and each group's densities, radii and braking times.
function P.derive_scales(state)
    -- state: the single configuration table for this case (see
    -- sim/lib/groups/state_schema.lua).
    require("state_schema").validate(state)

    local cgs = require("cgs")
    local c   = cgs.c
    local e   = cgs.e
    local me  = cgs.me
    local mp  = cgs.mp
    local pi  = math.pi

    state.c, state.e, state.me, state.mp, state.pi = c, e, me, mp, pi

    local background = schema.group_by_role(state, "background")
    -- A case may have no beam at all. What a beam supplies is a release of
    -- plasma into the box and, with it, the scales an expansion is measured by
    -- -- the Larmor radius `h` can be stated in, the braking time the run can be
    -- stated in, the braking radius the box can be sized by, and the energy the
    -- diagnostics normalize to. A case that is driven from the boundary instead
    -- of from a release has none of those, so each of them raises an error at
    -- the point where it is actually needed, naming what to state instead.
    local beams = schema.groups_by_role(state, "beam")

    local B0_vec, B0_abs = schema.ambient_field(state)
    local magnetic_field_alg = state.magnetic_field_alg
    local cold_electrons     = state.electrons == "cold"

    -- -----------------------------------------------------------------------
    -- ALFVEN SPEED AND BACKGROUND DRIFT
    -- -----------------------------------------------------------------------
    -- The background declares its density directly, a beam derives it
    -- from particle count and volume below; either way `group.density` is the
    -- physical ion density every other module reads.
    background.density = background.config.density

    -- The ambient field enters the derivation only through its magnitude --
    -- V_A0, the cyclotron frequencies, RL and Rb are all built from it -- so the
    -- direction never has to be reconstructed from a shape name or a tilt angle.
    local V_A0 = P.alfven_speed(B0_abs, background.density, background.mi)
    state.B0_abs, state.V_A0 = B0_abs, V_A0

    local flow_Ma = background.config.flow_Ma
    background.vx = flow_Ma.x * V_A0
    background.vy = flow_Ma.y * V_A0
    background.vz = flow_Ma.z * V_A0
    background.v  = DblVector(background.vx, background.vy, background.vz)
    background.v_abs = math.sqrt(background.vx^2 + background.vy^2 + background.vz^2)

    -- The ambient field the background streams through IS the declared vector;
    -- the dipole shapes overwrite the grid in init_field.lua, but these
    -- components remain what the inflow boundary injects.
    background.Bx0, background.By0, background.Bz0 = B0_vec.x, B0_vec.y, B0_vec.z

    -- Motional field E = -(v x B)/c, written out per component so it holds for
    -- any orientation of B0 and any background drift, not only for B along z.
    background.Ex0 = (-background.vy * background.Bz0 + background.vz * background.By0) / c
    background.Ey0 = (-background.vz * background.Bx0 + background.vx * background.Bz0) / c
    background.Ez0 = (-background.vx * background.By0 + background.vy * background.Bx0) / c

    -- -----------------------------------------------------------------------
    -- PLASMA FREQUENCIES AND LENGTH SCALES (background)
    -- -----------------------------------------------------------------------
    background.Wpi   = P.ion_plasma_frequency(background.Z, background.density, background.mi)
    background.c_Wpi = c / background.Wpi
    background.Wci   = P.ion_cyclotron_frequency(background.Z, B0_abs, background.mi)

    -- Per-beam velocity/Larmor radius, computed before `h` since `h`'s
    -- floor depends on RL.
    for _, group in ipairs(beams) do
        group.v_min = 0.0
        group.v_max = group.config.Ma * V_A0
        group.RL    = group.mi * group.v_max * c / (group.Z * e * B0_abs)
    end

    -- The grid step, in whichever of the three mutually exclusive ways the case
    -- stated it (see state_schema.lua). Only the `h_over_RL` form has anything
    -- to decide: it must resolve the MOST demanding (smallest RL) beam -- with
    -- several of them, sizing off the largest RL would silently under-resolve a
    -- smaller one, so this takes min(), mirroring the min()-over-beams rule used
    -- for Tt_case below.
    --
    -- Whatever that comes to is the step: there is no floor at the background
    -- inertial length. A step below d_i is a legitimate regime -- applicability
    -- check #1 knows it as the resolving one and holds it to the whistler CFL --
    -- and clamping here would only make the same resolution reachable by stating
    -- `h` or `h_over_di` and unreachable by stating `h_over_RL`, with the log
    -- still showing an `h_over_RL` that had decided nothing.
    local h
    if state.h ~= nil then
        h = state.h
    elseif state.h_over_di ~= nil then
        h = state.h_over_di * background.c_Wpi
    else
        if #beams == 0 then
            error("groups/physics.lua: state.h_over_RL sizes the step by a beam's "
                  .. "Larmor radius and this case has no beam -- state state.h or "
                  .. "state.h_over_di instead")
        end
        local RL_for_h = min_over(beams, function(g) return g.RL end)
        h = state.h_over_RL * RL_for_h
    end
    state.h = h
    pic_grid.step = h

    local cell_volume = h * h * h
    state.cell_volume = cell_volume

    local init_particles = require("init_particles")

    for _, group in ipairs(beams) do
        -- The beam's size is the three semi-axes the case declared, in cm, and
        -- nothing here scales them by `h`: refining the mesh refines the mesh
        -- and leaves the physical beam exactly where it was.
        group.Rx, group.Ry, group.Rz = group.config.Rx, group.config.Ry, group.config.Rz

        -- The volume the ions are spread over and the number of macroparticles
        -- that fill the same region both come from init_particles, which owns
        -- the shape -- so the density and the per-macroparticle weight cannot
        -- disagree with where the particles are actually placed.
        group.volume  = init_particles.region_volume(group)
        group.density = group.config.particles_num / group.volume

        group.Wpi   = 2 * group.Z * e * math.sqrt(pi * group.density / group.mi)
        group.c_Wpi = c / group.Wpi
        group.Wci   = group.Z * e * B0_abs / (group.mi * c)

        group.macro_dist = h / group.macro_on_step
        group.macro_num  = init_particles.count_region(group)
        group.ni         = group.config.particles_num / group.macro_num
    end

    local background_particle_boundary_cells_x  = 1
    local background_particle_boundary_cells_yz = 1
    background.particle_boundary_cells_x  = background_particle_boundary_cells_x
    background.particle_boundary_cells_yz = background_particle_boundary_cells_yz
    background.particle_boundary_width_x  = background_particle_boundary_cells_x  * h
    background.particle_boundary_width_y  = background_particle_boundary_cells_yz * h
    background.particle_boundary_width_z  = background_particle_boundary_cells_yz * h

    local background_flow_boundary_cells_x  = 2
    local background_flow_boundary_cells_yz = 1
    background.flow_boundary_cells_x  = background_flow_boundary_cells_x
    background.flow_boundary_cells_yz = background_flow_boundary_cells_yz
    background.flow_boundary_width_x  = background_flow_boundary_cells_x  * h
    background.flow_boundary_width_y  = background_flow_boundary_cells_yz * h
    background.flow_boundary_width_z  = background_flow_boundary_cells_yz * h

    -- The gyration the time step has to resolve is the fastest one anywhere the
    -- plasma can go, which is not in general the ambient one: a shape that puts
    -- a magnetized body in the box has its strongest field at the body's
    -- surface, and the plasma reaches it. Hence B_peak rather than B0_abs here
    -- -- for every shape whose field is strongest at infinity the two are the
    -- same number and this is the old line (see state_schema.peak_field).
    local B_peak = schema.peak_field(state)
    state.B_peak = B_peak

    local Wci_max = P.ion_cyclotron_frequency(background.Z, B_peak, background.mi)
    for _, group in ipairs(beams) do
        Wci_max = math.max(Wci_max, P.ion_cyclotron_frequency(group.Z, B_peak, group.mi))
    end
    state.Wci_max = Wci_max

    -- -----------------------------------------------------------------------
    -- ELECTRON THERMODYNAMICS (shared scale across all groups:
    -- Te == Spitzer_Te_ref for every group, beam and background alike)
    -- -----------------------------------------------------------------------
    local k_B       = 1.380649e-16
    local ln_Lambda = 10.0
    local Te_ref_eV = cold_electrons and 1.0e-6 or 1.0

    local Spitzer_Te_ref = Te_ref_eV * 11604.5
    state.Spitzer_Te_ref = Spitzer_Te_ref

    -- The closure supplies the resistivity a case does not state: none for cold
    -- electrons, the Spitzer value at Te_ref for thermal ones. A case that does
    -- state one keeps it, whichever closure it chose, and that is not a
    -- contradiction. Electron pressure and resistivity are separate terms of
    -- Ohm's law, and "cold" says only that Te is zero, which settles the first
    -- of them and nothing about the second.
    --
    -- What a case states here is not the plasma's own resistivity but an
    -- anomalous one, sized on the cell: it exists to erase a current layer
    -- thinner than h, which is a property of the grid rather than of the
    -- electron temperature. The Spitzer value could not do that work in any
    -- case -- at one electronvolt it is 1.1e-13, millions of times below what
    -- an unresolved layer needs.
    --
    -- A stated value stays uniform and constant in time without any further
    -- setting: eta(Te) scales as (Te_ref/Te)^1.5, and neither closure that
    -- leaves the electrons cold evolves Te away from Te_ref.
    local C_Spitzer = (4.0/3.0) * math.sqrt(2*pi) * e^2 * ln_Lambda * math.sqrt(me)
    local closure_resistivity = cold_electrons and 0.0
                                or (C_Spitzer / (k_B * Spitzer_Te_ref)^1.5)
    if state.resistivity == nil then
        state.resistivity = closure_resistivity
    end

    background.Te = Spitzer_Te_ref
    for _, group in ipairs(beams) do group.Te = Spitzer_Te_ref end

    local V_Pe = cold_electrons and 0.0
                 or math.sqrt(k_B * Spitzer_Te_ref / mp)
    state.V_Pe = V_Pe

    -- -----------------------------------------------------------------------
    -- TIME STEP (CFL CONDITIONS)
    -- -----------------------------------------------------------------------
    local beam_v_max_max = max_over(beams, function(g) return g.v_max end)
    local V_max        = math.max(beam_v_max_max, V_A0, V_Pe)
    local V_cfl_max     = math.max(V_max, background.v_abs)
    local V_domain_max  = math.max(beam_v_max_max, background.v_abs, V_A0)
    state.V_max, state.V_cfl_max, state.V_domain_max = V_max, V_cfl_max, V_domain_max

    local max_c_Wpi = math.max(background.c_Wpi,
                                max_over(beams, function(g) return g.c_Wpi end))

    local CFL_tau     = 0.5   * h / V_cfl_max
    local PSTD_tau    = 0.367 * h / V_cfl_max
    local Wci_tau     = 0.1   / Wci_max
    local CFL_tau_loc = (h / max_c_Wpi)^2 / (pi * math.sqrt(3) * Wci_max)
    local CFL_tau_Pe  = cold_electrons and math.huge or (0.5 * h / V_Pe)
    state.CFL_tau, state.PSTD_tau, state.Wci_tau, state.CFL_tau_loc, state.CFL_tau_Pe =
        CFL_tau, PSTD_tau, Wci_tau, CFL_tau_loc, CFL_tau_Pe

    local tau_factor = state.tau_factor or 0.2
    local tau
    if magnetic_field_alg == MagneticFieldAlg.PSTD then
        tau = tau_factor * math.min(CFL_tau, PSTD_tau, Wci_tau, CFL_tau_loc, CFL_tau_Pe)
    else
        tau = tau_factor * math.min(CFL_tau, Wci_tau, CFL_tau_loc, CFL_tau_Pe)
    end
    state.tau = tau

    -- -----------------------------------------------------------------------
    -- BRAKING RADII AND TIMES (per beam)
    -- -----------------------------------------------------------------------
    for _, group in ipairs(beams) do
        local V_max_g = math.max(group.v_max, V_A0, V_Pe)
        group.mass = group.config.particles_num * group.mi
        -- The kinetic energy the beam starts with follows the AIMING, not the
        -- shape: a radial release ramps the speed linearly from the center, so
        -- <v^2>/v_max^2 = 0.6 and the factor is 0.3, while a directed beam
        -- carries every particle at v_max and its energy is the plain 0.5*M*v^2.
        -- Rb/Rg below stay in the log as reference numbers only: the braking
        -- radius is an expansion concept, and directed cases size their box and
        -- run off the background scales instead.
        local W0_factor = (group.config.motion == "directed") and 0.5 or 0.3
        group.W0   = W0_factor * group.mass * V_max_g * V_max_g

        group.Rb    = (6 * group.W0 / (B0_abs * B0_abs)) ^ (1.0/3.0)
        group.Rb1   = (3 * group.config.particles_num / (4 * pi * background.density * background.Z)) ^ (1.0/3.0)
        group.Rg    = group.Rb / group.config.Ma ^ (2.0/3.0)
        group.Rt    = math.min(group.Rb, group.Rg)
        group.Tb    = group.Rb / V_max_g
        group.Tg    = group.Rg / V_max_g
        group.Tt    = math.min(group.Tb, group.Tg)
        group.Delta = (group.Rg / group.RL) ^ 2
        group.Eps   = group.RL / group.Rb
    end

    -- Case-level braking time: the fastest/closest-to-background beam
    -- is the one that determines the run's timescale (single-group case:
    -- numerically identical to that one group's Tt). A case with no beam has no
    -- braking time at all, and leaving state.Tt nil is the honest statement of
    -- that: build_domain below refuses state.braking_times, and the log prints
    -- no line rather than a made-up one.
    state.Tt = (#beams > 0) and min_over(beams, function(g) return g.Tt end) or nil

    background.macro_dist = h / background.macro_on_step

    if cold_electrons then
        pic_parameters.electron_thermal_conductivity = 0.0
    else
        pic_parameters.electron_thermal_conductivity = 1e-12 * h * h / tau
    end

    state.__scales_derived = true
    return state
end

-- Phase 2: build the grid and place the run on it, from the duration the case
-- stated in between (see state_schema.lua). Called by sim_core.run(), not by
-- the case directly.
function P.build_domain(state)
    if not state.__scales_derived then
        error("groups/physics.lua: physics.derive_scales(state) must run before "
              .. "the duration can be stated -- see state_schema.lua")
    end

    -- THE DURATION, in one of two mutually exclusive forms: braking times,
    -- which is the clock of every case whose physics is an expansion being
    -- stopped, or seconds outright, for the cases whose clock is something
    -- else (a cyclotron period, a wave transit).
    if state.braking_times ~= nil and state.duration ~= nil then
        error("groups/physics.lua: state.braking_times and state.duration say "
              .. "the same thing twice -- state one of them, see state_schema.lua")
    end
    if state.braking_times ~= nil then
        if state.Tt == nil then
            error("groups/physics.lua: state.braking_times measures the run in the "
                  .. "braking time of a beam and this case has no beam -- state "
                  .. "state.duration in seconds instead")
        end
        state.duration = state.braking_times * state.Tt
    end
    if state.duration == nil then
        error("groups/physics.lua: the case must state either state.braking_times "
              .. "or state.duration after physics.derive_scales(state) -- see "
              .. "state_schema.lua")
    end

    -- The mesh is derived from that, unless the case states it outright. Stated
    -- counts come as three: the box need not be a cube, so two of them cannot be
    -- guessed from the third.
    local stated = (state.nodes_x ~= nil) or (state.nodes_y ~= nil) or (state.nodes_z ~= nil)
    if stated and not (state.nodes_x and state.nodes_y and state.nodes_z) then
        error("groups/physics.lua: a case that states the mesh states all three "
              .. "of nodes_x, nodes_y, nodes_z -- the box need not be a cube")
    end
    -- Which of the two it was, kept for applicability check #6: a derived box
    -- already contains the front by construction, so only a stated mesh can
    -- fail that check.
    state.mesh_stated = stated

    local schema = require("state_schema")
    local background   = schema.group_by_role(state, "background")
    local beams = schema.groups_by_role(state, "beam")
    local init_particles = require("init_particles")

    local h           = state.h
    local cell_volume = state.cell_volume

    -- -----------------------------------------------------------------------
    -- THE MESH
    -- -----------------------------------------------------------------------
    -- Two ways in, one result. A case whose statement of the problem IS a mesh
    -- -- another code's grid to match, a box deliberately wider than the run
    -- needs -- writes the counts itself; every other case says only how long to
    -- compute, and the box follows from that.
    --
    -- It follows with nothing left to choose. The far side of the run is the
    -- plasma that starts at the edge of a beam and never slows down: it begins
    -- at `R_max` from the center and travels `V_domain_max * duration`, so a
    -- half-side of exactly that sum is the smallest box the stated duration can
    -- be computed in. Anything larger is unpaid-for cells; anything smaller
    -- ends the run at the boundary rather than at the time the case asked for.
    -- Hence no margin factor here: "how long to compute" fixes "how much room
    -- to give", and a free multiplier would only let the two disagree.
    local nodes_x, nodes_y, nodes_z = state.nodes_x, state.nodes_y, state.nodes_z
    if nodes_x == nil then
        if #beams == 0 then
            error("groups/physics.lua: a derived box is the room a beam needs to "
                  .. "expand into and this case has no beam -- state nodes_x, "
                  .. "nodes_y, nodes_z, see state_schema.lua")
        end
        local R_max = max_over(beams, function(g)
            return math.max(g.Rx, g.Ry, g.Rz)
        end)
        local n = nodes_for_length(h, 2.0 * (R_max + state.V_domain_max * state.duration))
        nodes_x, nodes_y, nodes_z = n, n, n
    end

    -- Odd is required, not repaired. The group centers below sit on the center
    -- node, which an even count does not have; deriving the count makes it odd,
    -- but adding 1 to a count the case chose would be the library quietly
    -- running a different problem than the one it was handed.
    for _, axis in ipairs({ { "x", nodes_x }, { "y", nodes_y }, { "z", nodes_z } }) do
        if axis[2] % 2 == 0 then
            error(string.format("groups/physics.lua: nodes_%s = %d is even -- the "
                  .. "group centers sit on the center node, and an even count has "
                  .. "no center node", axis[1], axis[2]))
        end
    end
    state.nodes_x, state.nodes_y, state.nodes_z = nodes_x, nodes_y, nodes_z

    pic_grid:resize(nodes_x, nodes_y, nodes_z)
    pic_grid:set_boundary_state(CellState.cs_absorptive)

    -- The box the engine actually built. A stated length is snapped to the mesh
    -- and so lands less than a cell from what the case asked for; everything
    -- that measures against the boundary uses these, never the stated length.
    local length_x, length_y, length_z =
        pic_grid:length_x(), pic_grid:length_y(), pic_grid:length_z()
    state.length_x, state.length_y, state.length_z = length_x, length_y, length_z

    -- The energy the per-step diagnostics divide by, so that their curves are
    -- fractions of something the case actually has. For a release that is the
    -- beams' own initial kinetic energy -- the quantity the run is about, which
    -- is spent into the field and the background as the beam brakes. A case
    -- driven from the boundary spends nothing of its own: what crosses the box
    -- is the flow, so the scale is the flow's kinetic energy content, one box
    -- volume of streaming background.
    local W_ref = 0.0
    for _, group in ipairs(beams) do W_ref = W_ref + group.W0 end
    if #beams == 0 then
        W_ref = 0.5 * background.density * background.mi * background.v_abs^2
                * length_x * length_y * length_z
    end
    if W_ref <= 0.0 then
        error("groups/physics.lua: the diagnostics normalize by an energy and this "
              .. "case has none -- a case with no beam needs a background that "
              .. "moves (config.flow_Ma)")
    end
    state.W_ref = W_ref

    -- The center node, in cells and in cm. It is where a group sits unless it
    -- states a shift, and it is also what everything that used to mean "where
    -- the first beam is" falls back to when there is no beam: the anchor of a
    -- box-centred field shape, the origin of the background lattice, the slice
    -- the diagnostics cut. Published on `state` so those modules read the one
    -- number instead of each recomputing it from the node counts.
    local center_x = math.floor(0.5 * nodes_x)
    local center_y = math.floor(0.5 * nodes_y)
    local center_z = math.floor(0.5 * nodes_z)
    state.center_x_node, state.center_y_node, state.center_z_node = center_x, center_y, center_z
    state.center_x, state.center_y, state.center_z = h * center_x, h * center_y, h * center_z

    for _, group in ipairs(beams) do
        local shift = group.config.center_shift_h or {}
        local shift_x_h = tonumber(shift.x or shift[1] or 0.0)
        local shift_y_h = tonumber(shift.y or shift[2] or 0.0)
        local shift_z_h = tonumber(shift.z or shift[3] or 0.0)
        group.center_shift_x_h = shift_x_h
        group.center_shift_y_h = shift_y_h
        group.center_shift_z_h = shift_z_h

        group.x = h * (center_x + shift_x_h)
        group.y = h * (center_y + shift_y_h)
        group.z = h * (center_z + shift_z_h)
        group.x_node = math.floor(group.x / h + 0.5)
        group.y_node = math.floor(group.y / h + 0.5)
        group.z_node = math.floor(group.z / h + 0.5)
        -- The region in absolute coordinates, built once the center is known:
        -- init_field.lua's Te fill asks it which cells are inside the beam, and
        -- the background counting/placement below ask it which lattice points to
        -- leave out. One object, so those three cannot disagree.
        group.region = init_particles.region_of(group)
    end

    local exclude_regions = init_particles.build_exclude_regions(beams)
    -- The lattice origin comes from init_particles, which is also what places
    -- the particles: counted here and placed there from the same point, or the
    -- count and the actual placed number diverge.
    local origin = init_particles.lattice_origin(state, beams)
    -- Published because the inflow injector has to put its planes on this same
    -- lattice; a plane on a lattice of its own would convect a density seam
    -- through the box.
    state.lattice_origin = origin
    background.macro_num = init_particles.count_uniform_minus_regions(
        origin, length_x, length_y, length_z, background.macro_dist,
        background.particle_boundary_width_x,
        background.particle_boundary_width_y,
        background.particle_boundary_width_z,
        exclude_regions)
    background.ni = background.density * cell_volume / background.macro_on_step^3

    local total_macro_num = background.macro_num
    for _, group in ipairs(beams) do total_macro_num = total_macro_num + group.macro_num end
    state.total_macro_num = total_macro_num

    -- -----------------------------------------------------------------------
    -- SIMULATION DURATION
    -- -----------------------------------------------------------------------
    local full_time_steps = math.floor(state.duration / state.tau)
    state.full_time_steps = full_time_steps
    if state.magnetic_field_alg == MagneticFieldAlg.PSTD
       and state.pstd_quick_test_steps ~= nil then
        pic_parameters.time_steps = math.min(full_time_steps, state.pstd_quick_test_steps)
    else
        pic_parameters.time_steps = full_time_steps
    end

    return state
end

return P
