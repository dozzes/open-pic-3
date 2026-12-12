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

-- Per-state snapshots taken at the end of derive_scales(), read by
-- check_post_derive_writes() -- see the note at the end of derive_scales().
-- Weak keys, so holding a snapshot never keeps a state table alive.
local post_derive_snapshot = setmetatable({}, { __mode = "k" })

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
    local isothermal         = state.electrons == "isothermal"

    -- -----------------------------------------------------------------------
    -- ALFVEN SPEED AND BACKGROUND DRIFT
    -- -----------------------------------------------------------------------
    -- The background declares its density directly, a beam derives it
    -- from particle count and volume below; either way `group.density` is the
    -- physical ion density every other module reads.
    background.density = background.config.density
    -- What the grid holds is not that number. Every ion deposits its charge and
    -- not itself, so a background of Z-fold ions fills the cells with Z*n_i --
    -- the electron density, which is what Ohm's law divides by and what the
    -- density floor is compared against. The two numbers differ only for a
    -- multiply charged background, and until 2026-09-07 the boundary layers, the
    -- floor and the scale the dumps divide by all took the ion density and so
    -- were wrong by exactly Z for such a case: a uniform background acquired a
    -- Z-fold step in density at the wall, and with warm electrons a pressure
    -- gradient with it. Everything that talks to the grid reads the line below;
    -- everything that talks about the ions -- the Alfven speed, the cyclotron
    -- frequencies, the weight of a macroparticle -- reads the line above.
    background.charge_density = background.density * background.Z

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
    -- Isothermal electrons carry the case's own temperature, as Hybrid-VPIC's
    -- te with eos_gamma = 1.
    local Te_ref_eV = cold_electrons and 1.0e-6
                      or isothermal and state.electron_temperature_eV or 1.0

    -- Derived, not declared: the reference temperature belongs to the closure
    -- (see state_schema.lua at eta_constant -- a case-facing Te_ref would be a
    -- second name for `resistivity`). It lands on `state` like tau or h does,
    -- and sim_core sends it to the engine -- or 0.0, the engine's off switch
    -- for the eta(Te) law, when the case states eta_constant.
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
    local closure_resistivity = (cold_electrons or isothermal) and 0.0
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

    -- Warm ions: the step is held to the drift plus four thermal speeds.
    local thermal = require("thermal")
    for _, group in ipairs(state.groups) do
        group.v_th = thermal.thermal_speed(group.config.temperature_eV, group.mi)
        if group.v_th > 0.0 then
            local drift = (group.role == "beam") and group.v_max or group.v_abs
            V_cfl_max = math.max(V_cfl_max, drift + 4.0 * group.v_th)
        end
    end

    local V_domain_max  = math.max(beam_v_max_max, background.v_abs, V_A0)
    state.V_max, state.V_cfl_max, state.V_domain_max = V_max, V_cfl_max, V_domain_max

    local max_c_Wpi = math.max(background.c_Wpi,
                                max_over(beams, function(g) return g.c_Wpi end))

    local CFL_tau     = 0.5   * h / V_cfl_max
    local PSTD_tau    = 0.367 * h / V_cfl_max
    local Wci_tau     = 0.1   / Wci_max

    -- Keep the historical whistler reference and its conservative PSTD
    -- envelope factor: max sum K_Yee,a^2=12/h^2 versus max sum k_a^2=3*pi^2/h^2.
    -- This is not the exact frequency ratio of the production solvers: only
    -- Faraday is spectral, while Ampere remains Yee. A uniform parallel 1-D
    -- Hall mode has omega proportional to k*K_Yee, not k^2; its Nyquist ratio
    -- to the all-Yee mode is pi/2. The 4/pi^2 convention is retained so this
    -- clarification changes no timestep. It is not a nonlinear/boundary
    -- stability proof; MPC can amplify undamped imaginary modes at any step.
    -- The engine applies the same factor to the margin it reports every step
    -- (whistler_curl_reach, src/core/field_solver.h); the two are the same limit
    -- seen from the two sides and have to agree, or the log contradicts the run.
    local curl_reach  = (magnetic_field_alg == MagneticFieldAlg.PSTD) and (4.0 / pi^2) or 1.0
    -- Same analytic ||Q||^2 bound as hall_spectral_correction.h; no claim of
    -- nonlinear or time-integrator stability follows from this envelope.
    if state.ohm_experimental_spectral_correction then curl_reach = curl_reach / 12.0 end
    if state.ohm_experimental_compatible_curl then curl_reach = curl_reach * 4.0 / pi^2 end
    local CFL_tau_loc = curl_reach * (h / max_c_Wpi)^2 / (pi * math.sqrt(3) * Wci_max)
    local CFL_tau_Pe  = cold_electrons and math.huge or (0.5 * h / V_Pe)
    state.CFL_tau, state.PSTD_tau, state.Wci_tau, state.CFL_tau_loc, state.CFL_tau_Pe =
        CFL_tau, PSTD_tau, Wci_tau, CFL_tau_loc, CFL_tau_Pe

    local tau_factor = state.tau_factor

    -- Of the limits above, only CFL_tau_loc -- the whistler one -- belongs to
    -- the field advance; the rest are about how far a particle may travel and
    -- how finely its gyration is sampled, and they bind the step the PARTICLES
    -- are pushed with. Splitting them is what field subcycling is for: with N
    -- pieces per step the field is advanced with tau/N, so the whistler limit
    -- constrains tau/N rather than tau and enters the minimum multiplied by N.
    -- At N = 1 the expression is the old one term for term.
    local ion_tau = math.min(CFL_tau, Wci_tau, CFL_tau_Pe)
    if magnetic_field_alg == MagneticFieldAlg.PSTD then
        ion_tau = math.min(ion_tau, PSTD_tau)
    end

    -- "auto" is the smallest count that takes the whistler limit out of the ion
    -- step entirely, leaving tau set by the flow CFL and the gyration alone.
    -- Sized on the raw limits rather than on the factored ones, since
    -- tau_factor multiplies both sides and cancels.
    local substeps = state.field_substeps
    if substeps == "auto" then
        substeps = math.max(1, math.ceil(ion_tau / CFL_tau_loc))
    elseif type(substeps) ~= "number" or substeps < 1 or substeps % 1 ~= 0 then
        error(string.format(
            "groups/physics.lua: state.field_substeps = %s -- it is the number of "
            .. "field advances per ion step, so an integer >= 1 or the string "
            .. "\"auto\"", tostring(state.field_substeps)), 0)
    end
    state.field_substeps = substeps

    local tau = tau_factor * math.min(ion_tau, substeps * CFL_tau_loc)
    state.tau = tau
    -- The step the FIELD is advanced with. Everything whose stability is set by
    -- the field advance rather than by the particles is weighed against this
    -- one, and it is what the applicability checks compare CFL_tau_loc against.
    state.tau_field = tau / substeps

    -- -----------------------------------------------------------------------
    -- BRAKING RADII AND TIMES (per beam)
    -- -----------------------------------------------------------------------
    for _, group in ipairs(beams) do
        -- The speed the beam actually starts with, and nothing else. This used
        -- to read max(group.v_max, V_A0, V_Pe), which quietly substituted a
        -- BACKGROUND wave speed for the beam's own as soon as the background
        -- was rarefied enough for V_A0 to overtake it -- and W0, Rb, Tb below
        -- would then all describe a beam that does not exist. A beam's kinetic
        -- energy is its own mass and its own speed; its time to the braking
        -- radius is that radius over that same speed. The substitution mattered
        -- exactly in the sub-Alfvenic regime (Ma < 1), which is the regime the
        -- KI-1 jet lives in, so it had to go before that case could be posed at
        -- all. Checked against all 170 recorded runs before changing it: in
        -- none of them did the max() bind, so every existing case reproduces
        -- number for number.
        local V_max_g = group.v_max
        group.mass = group.config.particles_num * group.mi
        -- The kinetic energy the beam starts with follows both the aiming and
        -- the shape.  init_particles owns the velocity formulas and therefore
        -- owns this coefficient as well: an ellipsoidal radial release is 0.3,
        -- a directed population is 0.5, while a radial cone has a constant
        -- axial speed plus its apex-directed transverse spread.
        -- Rb/Rg below stay in the log as reference numbers only: the braking
        -- radius is an expansion concept, and directed cases size their box and
        -- run off the background scales instead.
        local W0_factor = init_particles.kinetic_energy_factor(group)
        group.W0   = W0_factor * group.mass * V_max_g * V_max_g

        -- Braking radius from the beam's own energy balance: it stops where the
        -- kinetic energy it started with equals the magnetic energy it has had
        -- to push out of the way. The volume swept out to R is (Omega/3)R^3 for
        -- a release of solid angle Omega, so
        --
        --   W0 = (B0^2/8pi)(Omega/3)R^3   ->   Rb = (24pi*W0/(Omega*B0^2))^(1/3),
        --
        -- which is the familiar (6*W0/B0^2)^(1/3) at Omega = 4pi and stays that
        -- for every ellipsoidal and directed population. It was the ONLY form
        -- here, and applying a whole sphere's balance to a narrow cone made the
        -- radius too small by (4pi/Omega)^(1/3) -- a factor of 2.3 at one
        -- steradian, which is the opening a laser-plasma plume is released into.
        -- Cone cases therefore log a different Rb than they did before this,
        -- and with it Rg, Rt, Tb, Tt, Delta and Eps; each archived run keeps its
        -- own numbers in its lua_params.txt.
        --
        -- This is an energy balance and nothing more. A pressure balance at the
        -- front, which is what an experiment usually reports, carries its own
        -- O(1) constant and its own density model, and the two must not be read
        -- as the same number.
        local Omega = init_particles.release_solid_angle(group)
        group.Rb    = (24 * pi * group.W0 / (Omega * B0_abs * B0_abs)) ^ (1.0/3.0)
        -- What brakes the beam here is the background MASS it sweeps up, so
        -- the radius at which mass loading matches the beam is set by masses
        -- and not by head counts, over the same swept volume as above:
        -- (Omega/3)*R^3 * n_bg * m_bg = particles_num * m_i. Two things used to
        -- be missing from this line. The mass ratio, exact for the equal-mass
        -- cases that came before and wrong by (m_i/m_bg)^(1/3) for any other --
        -- 1.357 for the 2.5-mp KI-1 plume. And the solid angle, which belongs
        -- here for exactly the reason it belongs in Rb: a cone sweeps up the
        -- background of a cone. Together they decide whether the background or
        -- the field stops the beam first, so getting either wrong inverts the
        -- answer.
        --
        -- Rg below is this same radius reached from the other side, and the two
        -- agree identically at W0 = (1/2)*mass*V^2. A release whose energy
        -- factor is not 1/2 keeps them apart by (2*W0_factor)^(1/3) -- 1.065 for
        -- a radial cone, 0.843 for a radial ellipsoid -- which is a difference
        -- of convention and not of physics.
        group.Rb1   = (3 * group.config.particles_num * group.mi
                       / (Omega * background.density * background.Z * background.mi)) ^ (1.0/3.0)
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

    -- The closure supplies the electron thermal diffusivity a case does not
    -- state, on the same terms as the resistivity above: none for cold
    -- electrons, a diffusion sized on the cell (~ h^2/tau) for thermal ones.
    -- A case that does state one keeps it -- 0.0 is how a thermal case
    -- switches conduction off while keeping the pressure gradient.
    if state.electron_thermal_diffusivity == nil then
        state.electron_thermal_diffusivity = (cold_electrons or isothermal) and 0.0
                                              or 1e-12 * h * h / tau
    end

    require("resistive_closure").finish_derivation(state)
    state.__scales_derived = true

    -- What `state` holds as of this return, kept so that sim_core.run() can
    -- tell a late declaration from a typo. Between this call and run() the
    -- case may still write any schema field -- the duration, a mesh, a value
    -- that needs the derived h or tau. But a name outside the schema written
    -- there would bypass the validation above and be silently ignored, and a
    -- derived value overwritten there would run one number while the log keeps
    -- another; check_post_derive_writes() below turns both into errors.
    local snapshot = {}
    for k, v in pairs(state) do snapshot[k] = v end
    post_derive_snapshot[state] = snapshot

    return state
end

-- Called by sim_core.run(): between derive_scales() and run() only schema
-- fields may appear on `state` or change value -- see the note at the end of
-- derive_scales() -- and of those, not the ones the derivation is built from.
function P.check_post_derive_writes(state)
    local snapshot = post_derive_snapshot[state]
    if snapshot == nil then return end
    local known = {}
    for _, field in ipairs(schema.SCHEMA) do known[field.name] = true end
    local offenders = {}
    for k, v in pairs(state) do
        if not known[k] then
            if snapshot[k] == nil then
                offenders[#offenders + 1] = string.format(
                    "state.%s -- nothing in sim/lib/groups reads it", tostring(k))
            elseif not rawequal(snapshot[k], v) then
                offenders[#offenders + 1] = string.format(
                    "state.%s -- a derived value, not a setting", tostring(k))
            end
        end
    end
    -- The inputs of the derivation, which being schema fields would otherwise
    -- pass the loop above. A case may still state whatever the derivation does
    -- not read; what it may not do is move a number the scales were built FROM,
    -- because h, tau and every margin weighed against them keep the value that
    -- was in the table at the time, while the engine is handed the new one. The
    -- substep count is where that showed: named after the call, it divided the
    -- field advance the run actually made and divided nothing in the whistler
    -- limit the run checked itself against, and a case that asked for 64 pieces
    -- printed a field step 64 times too long and called it safe.
    for _, field in ipairs(schema.SCHEMA) do
        if field.derive_input
           and not rawequal(snapshot[field.name], state[field.name]) then
            offenders[#offenders + 1] = string.format(
                "state.%s -- physics.derive_scales(state) is built from it, so "
                .. "state it before that call", field.name)
        end
    end
    if #offenders > 0 then
        table.sort(offenders)
        error(string.format(
            "groups/physics.lua: written after derive_scales(state), where a "
            .. "case may still state a schema field the derivation does not "
            .. "read, and nothing else (see state_schema.lua):\n"
            .. "    %s", table.concat(offenders, "\n    ")), 0)
    end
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
    pic_parameters.time_steps = full_time_steps
    if state.max_time_steps ~= nil then
        pic_parameters.time_steps = math.min(full_time_steps, state.max_time_steps)
    end

    -- Optional short setup/smoke run without maintaining a separate input file:
    --   $env:OPENPIC_MAX_STEPS=1; open-pic.exe main.lua
    -- Applied here rather than by each case, so every case using this pipeline
    -- gets it for free and the "time steps" row sim_core.lua prints further
    -- down (and every stage after it) already sees the capped count.
    local max_steps = tonumber(os.getenv("OPENPIC_MAX_STEPS") or "")
    if max_steps and max_steps > 0 then
        pic_parameters.time_steps = math.min(pic_parameters.time_steps, math.floor(max_steps))
    end

    return state
end

return P
