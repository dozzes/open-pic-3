-- Shared helpers for small verification tasks.
--
-- These tasks intentionally bypass sim_core.lua: they build controlled
-- uniform-plasma setups directly so verification cases are not contaminated by
-- cloud initialization or production-case parameter derivation.

local P = {}

local cgs = require("cgs")
local physics = require("verification_physics")

local function default(value, fallback)
    if value == nil then return fallback end
    return value
end

local function install_cylindrical_sources(params, nodes, h)
    local sources = params.cylindrical_sources or params.cylindrical_source
    if not sources then return end
    if sources.radius or sources.vx or sources.density then
        sources = { sources }
    end

    local base_on_iteration_begin = on_iteration_begin
    for _, source in ipairs(sources) do
        source.accum = 0.0
        source.group_name = source.group_name or "backgr"
        source.group_id   = pic_particle_groups:get_group(source.group_name).id
        source.part_dist = source.part_dist or h
        source.radius = source.radius or (4.0 * h)
        source.cy = default(source.cy, 0.5 * (nodes - 1) * h)
        source.cz = default(source.cz, 0.5 * (nodes - 1) * h)
        source.vx = default(source.vx, 0.0)
        source.vy = default(source.vy, 0.0)
        source.vz = default(source.vz, 0.0)
        source.density = default(source.density, params.backgr_dens)
        source.ni = source.density * h * h * h
        -- The initial lattice's phase and extent, (n+0.5)*h for n = 1 .. nodes-3:
        -- source plasma then lands exactly where the load it joins stands, and
        -- clears the kill zone by half a cell at both ends. Whole nodes, h to
        -- (nodes-2)*h, put the end rows on the kill line at one end and past it
        -- at the other -- check_particle.cpp keeps a particle while its home cell
        -- is neither the first nor the last of the nodes-1 cells.
        source.y0 = source.y0 or (1.5 * h)
        source.y1 = source.y1 or ((nodes - 2.5) * h)
        source.z0 = source.z0 or (1.5 * h)
        source.z1 = source.z1 or ((nodes - 2.5) * h)
    end

    function on_iteration_begin()
        if base_on_iteration_begin then base_on_iteration_begin() end
        -- The source below creates particles, and pic_particles:add() keeps
        -- whatever any rank hands it, so one rank has to do the creating or the
        -- injected density comes out multiplied by the number of ranks. Same
        -- rule and same cost as in sim/lib/groups/callbacks.lua.
        if pic_parameters.process_idx ~= 0 then return end

        for _, source in ipairs(sources) do
            local vx_abs = math.abs(source.vx)
            if vx_abs > 0.0 and source.part_dist > 0.0 and source.ni > 0.0 then

                source.accum = source.accum + vx_abs * pic_parameters.tau
                if source.accum >= source.part_dist then

                    local planes = math.floor(source.accum / source.part_dist)
                    local residual = source.accum - planes * source.part_dist
                    local edge = source.edge_x or h
                    local x_in = (source.vx >= 0.0) and edge or ((nodes - 1) * h - edge)
                    local x_sign = (source.vx >= 0.0) and 1.0 or -1.0

                    for plane = (planes - 1), 0, -1 do
                        local x = x_in + x_sign * (residual + plane * source.part_dist)
                        for y = source.y0, source.y1, source.part_dist do
                        for z = source.z0, source.z1, source.part_dist do
                            local dy = y - source.cy
                            local dz = z - source.cz
                            if (dy * dy + dz * dz) <= source.radius * source.radius then
                                pic_particles:add(source.group_id, x, y, z,
                                    source.vx, source.vy, source.vz, source.ni)
                            end
                        end
                        end
                    end

                    source.accum = residual
                end
            end
        end
    end
end

function P.run(params)
    require("print_mpi")
    require("verification_callbacks")

    proc_idx = pic_parameters.process_idx

    -- Particles below are created identically on every rank (no rank
    -- partitioning), so an MPI run would multiply density by process_num.
    if pic_parameters.process_num > 1 then
        error("verification tasks are single-process only: they fill pic_particles on every rank")
    end

    pi = math.pi
    c  = cgs.c
    e  = cgs.e
    me = cgs.me
    mp = cgs.mp

    case_name   = params.case_name or "verification"
    h           = default(params.h, 1.0)
    -- Per-axis node counts default to the single `nodes` value (cubic grid,
    -- the shape every existing verification case uses). A case may override
    -- one axis independently (e.g. to push an absorbing boundary further
    -- from a region of interest) via nodes_x/nodes_y/nodes_z without
    -- affecting the other two.
    local nodes   = default(params.nodes, 17)
    local nodes_x = default(params.nodes_x, nodes)
    local nodes_y = default(params.nodes_y, nodes)
    local nodes_z = default(params.nodes_z, nodes)
    local steps = default(params.time_steps, 4)
    local save_steps = default(params.save_time_steps, 1)

    backgr_mi   = default(params.backgr_mi, cgs.mp)
    backgr_dens = default(params.backgr_dens, 1.0)
    backgr_Z    = default(params.backgr_Z, 1.0)
    -- Deposition weights every ion by its charge number, so what the grid holds
    -- in NP is the charge density Z*n_i, not the ion density. Everything that
    -- writes a grid quantity or is compared against one -- the initial load
    -- below, the density floor, the dump scale, the boundary layers in
    -- verification_bound_cond.lua -- goes through this one; everything that is
    -- about the ions themselves (the Alfven speed, the cyclotron and plasma
    -- frequencies, the macroparticle weight) keeps backgr_dens. The two differ
    -- only when a case asks for a multiply charged background, which none did
    -- before 2026-09-07.
    backgr_charge_dens = backgr_dens * backgr_Z
    Bz0         = default(params.Bz0, 1.0)

    B0   = math.abs(Bz0)
    V_A0 = physics.alfven_speed(B0, backgr_dens, backgr_mi)
    backgr_Wci   = physics.ion_cyclotron_frequency(backgr_Z, B0, backgr_mi)
    backgr_Wpi   = physics.ion_plasma_frequency(backgr_Z, backgr_dens, backgr_mi)
    backgr_c_Wpi = c / backgr_Wpi

    backgr_vx = default(params.backgr_vx, 0.0)
    backgr_vy = default(params.backgr_vy, 0.0)
    backgr_vz = default(params.backgr_vz, 0.0)
    backgr_v  = DblVector(backgr_vx, backgr_vy, backgr_vz)
    backgr_v_abs = math.sqrt(backgr_vx * backgr_vx + backgr_vy * backgr_vy + backgr_vz * backgr_vz)

    backgr_Ex0 = -backgr_vy * Bz0 / c
    backgr_Ey0 =  backgr_vx * Bz0 / c
    backgr_Ez0 = 0.0

    pic_grid.step = h
    pic_grid:resize(nodes_x, nodes_y, nodes_z)
    pic_grid:set_boundary_state(CellState.cs_absorptive)

    length_x = pic_grid:length_x()
    length_y = pic_grid:length_y()
    length_z = pic_grid:length_z()

    cloud_x_node = math.floor(0.5 * nodes_x)
    cloud_y_node = math.floor(0.5 * nodes_y)
    cloud_z_node = math.floor(0.5 * nodes_z)
    cloud_x = h * cloud_x_node
    cloud_y = h * cloud_y_node
    cloud_z = h * cloud_z_node
    cloud_R0 = 0.0
    cloud_R0_Sq = 0.0
    cloud_W0 = 1.0

    backgr_flow_boundary_cells_x = 2
    backgr_flow_boundary_cells_yz = 1
    -- Where the injected planes (verification_callbacks.lua: add_inflow_plane_x)
    -- start on each axis. All three carry the initial lattice's phase below,
    -- (n+0.5)*h, so that injected plasma lands exactly where the initial load
    -- stands.
    --
    -- Along X the phase is what keeps the plasma uniform: the injected planes
    -- queue up behind the initial ones, and half a cell of offset leaves a gap
    -- of 1.5h instead of h at the junction -- a density seam that then rigidly
    -- translates through the box at backgr_vx and shows up as a transient NP
    -- anomaly when it crosses a sampling point (diagnosed 2026-07-18 via
    -- INFLOW_DENSITY_CONSERVATION).
    --
    -- Across the flow there is no such junction -- nothing moves in Y or Z, so a
    -- given plane keeps its transverse sites forever, and a lattice of spacing h
    -- deposits exactly uniform density at any phase. What the phase buys there is
    -- clearance: starting at h put the outermost injected row exactly on the kill
    -- line (check_particle.cpp keeps a particle while its coordinate is >= h), so
    -- the first roundoff-sized push decided by coin toss whether that row lived,
    -- and it left the near-wall density profile of injected plasma half a cell
    -- off the initial load's.
    backgr_particle_boundary_width_x = 1.5 * h
    backgr_particle_boundary_width_y = 1.5 * h
    backgr_particle_boundary_width_z = 1.5 * h
    backgr_part_dist = h
    backgr_ni = backgr_dens * h * h * h

    local speed_limit = math.max(V_A0, backgr_v_abs, 1.0)
    local tau_cfl = 0.05 * h / speed_limit
    local tau_wci = 0.02 / math.max(backgr_Wci, 1.0e-30)
    local tau = default(params.tau, math.min(tau_cfl, tau_wci))
    pic_parameters.tau = tau
    pic_parameters.time_steps = steps
    pic_parameters.save_time_steps = save_steps
    pic_parameters.dens_cutoff = default(params.dens_cutoff, 0.1 * backgr_charge_dens)
    pic_parameters.save_particle_diagnostics = default(params.save_particle_diagnostics, false)
    pic_parameters.save_all_particles = false
    pic_parameters.save_whole_grid = default(params.save_whole_grid, true)
    pic_parameters.save_grid_x_plains = default(params.save_grid_x_plains, false)
    pic_parameters.save_grid_y_plains = default(params.save_grid_y_plains, false)
    pic_parameters.save_grid_z_plains = default(params.save_grid_z_plains, true)
    pic_parameters.push_method = ParticlePushAlg.Boris
    pic_parameters.scatter_method = params.scatter_alg or ScatterAlg.Standard
    -- OhmLaw.Pair with the Standard scatter runs its particles on
    -- CompatibleQuadratic (Parameters::resolve_particle_operator).
    pic_parameters.ohm_law = params.ohm_law or OhmLaw.Standard
    pic_parameters.magnetic_field_alg = params.magnetic_field_alg or MagneticFieldAlg.FDTD
    pic_parameters.field_time_integrator = params.field_time_integrator or FieldTimeIntegrator.MidpointPredictorCorrector
    pic_parameters.field_substeps = default(params.field_substeps, 1)
    pic_parameters.save_divb_diagnostics = default(params.save_divb_diagnostics, false)
    pic_parameters.isotropic_curl_enabled = default(params.isotropic_curl_enabled, false)
    pic_parameters.isotropic_curl_weight = default(params.isotropic_curl_weight, 1.0 / 24.0)
    pic_parameters.resistivity = default(params.resistivity, 0.0)
    pic_parameters.Spitzer_Te_ref = default(params.Spitzer_Te_ref, 1.0)
    pic_parameters.electron_thermal_diffusivity = 0.0

    pic_parameters.L_scale = default(params.L_scale, h)
    pic_parameters.T_scale = default(params.T_scale, 1.0 / math.max(backgr_Wci, 1.0e-30))
    pic_parameters.U_scale = default(params.U_scale, math.max(V_A0, 1.0))
    pic_parameters.N_scale = backgr_charge_dens
    pic_parameters.E_scale = default(params.E_scale, math.max((V_A0 / c) * B0, 1.0))
    pic_parameters.B_scale = default(params.B_scale, math.max(B0, 1.0))

    -- ParticleGroups stores charge and mass in proton units, and this library
    -- already derives V_A0, backgr_Wci, backgr_Wpi -- and through them tau,
    -- T_scale, U_scale and E_scale -- from params.backgr_mi/backgr_Z above.
    -- Registering the group as (1,1) regardless pinned the pusher to a proton
    -- while every scale in the log described the requested ion, and nothing
    -- reported the disagreement. Pass what the case asked for.
    pic_particle_groups:create_group("backgr", backgr_Z, backgr_mi / mp,
                                     Diagnostics.save_grid_values)
    if backgr_v_abs > 0.0 then
        pic_particle_groups:set_boundary_kind("backgr", BoundaryKind.FlowBackground)
    end
    install_cylindrical_sources(params, nodes, h)

    -- Extra co-located ion populations (e.g. a drifting beam superposed on
    -- the "backgr" core), each filled with its own uniform density/velocity
    -- at the SAME lattice positions as the core -- params.extra_groups is a
    -- list of { name, density, velocity = DblVector(...), mass, charge,
    -- diagnostics }. Not spatially varying (unlike density_fn/velocity_fn
    -- on the core group) since every case needing this so far wants a
    -- uniform drifting population, not a spatial profile.
    local extra_groups = params.extra_groups or {}
    for _, eg in ipairs(extra_groups) do
        local charge = default(eg.charge, 1.0)
        local mass   = default(eg.mass, 1.0)
        pic_particle_groups:create_group(eg.name, charge, mass, eg.diagnostics or Diagnostics.save_grid_values)
        if eg.velocity and (math.abs(eg.velocity.x) + math.abs(eg.velocity.y) + math.abs(eg.velocity.z)) > 0.0 then
            pic_particle_groups:set_boundary_kind(eg.name, BoundaryKind.FlowBackground)
        end
    end

    local particle_positions = {}
    local ppc = params.particles_per_cell or { x = 1, y = 1, z = 1 }
    local ppc_x = default(ppc.x, 1)
    local ppc_y = default(ppc.y, 1)
    local ppc_z = default(ppc.z, 1)
    assert(ppc_x >= 1 and ppc_y >= 1 and ppc_z >= 1,
        "particles_per_cell components must be positive")
    local macro_per_cell = ppc_x * ppc_y * ppc_z
    -- Cell indices, not node indices: a grid of N nodes spans N-1 cells, 0..N-2,
    -- and check_particle.cpp keeps one cell of absorbing layer at each face, so
    -- the live cells are 1 .. N-3. Filling up to N-2, as this used to, put the
    -- outermost plane of every face in the layer that is now swept.
    for i = 1, nodes_x - 3 do
    for j = 1, nodes_y - 3 do
    for k = 1, nodes_z - 3 do
        for si = 0, ppc_x - 1 do
        for sj = 0, ppc_y - 1 do
        for sk = 0, ppc_z - 1 do
            particle_positions[#particle_positions + 1] = {
                x = (i + (si + 0.5) / ppc_x) * h,
                y = (j + (sj + 0.5) / ppc_y) * h,
                z = (k + (sk + 0.5) / ppc_z) * h
            }
        end
        end
        end
    end
    end
    end

    local initialized_extra_count = 0
    for _, eg in ipairs(extra_groups) do
        if eg.initialize ~= false then
            initialized_extra_count = initialized_extra_count + 1
        end
    end
    pic_particles.size = #particle_positions * (1 + initialized_extra_count)
    local backgr_group_id = pic_particle_groups:get_group("backgr").id
    for p = 1, #particle_positions do
        local pos = particle_positions[p]
        local v = backgr_v
        if params.velocity_fn then
            v = params.velocity_fn(pos.x, pos.y, pos.z)
        end
        local dens = backgr_dens
        if params.density_fn then
            dens = params.density_fn(pos.x, pos.y, pos.z)
        end
        pic_particles:set(p - 1, backgr_group_id, pos.x, pos.y, pos.z, v.x, v.y, v.z,
            dens * h * h * h / macro_per_cell)
    end

    local next_index = #particle_positions
    for gi, eg in ipairs(extra_groups) do
        if eg.initialize ~= false then
            local group_id = pic_particle_groups:get_group(eg.name).id
            for p = 1, #particle_positions do
                local pos = particle_positions[p]
                pic_particles:set(next_index, group_id, pos.x, pos.y, pos.z,
                    eg.velocity.x, eg.velocity.y, eg.velocity.z,
                    eg.density * h * h * h / macro_per_cell)
                next_index = next_index + 1
            end
        end
    end

    for i = 0, nodes_x - 1 do
    for j = 0, nodes_y - 1 do
    for k = 0, nodes_z - 1 do
        local x = i * h
        local y = j * h
        local z = k * h
        local cell = pic_grid:at(i, j, k)
        local dens = backgr_dens
        if params.density_fn then
            dens = params.density_fn(x, y, z)
        end
        -- Times the charge number, because the first deposition overwrites this
        -- with the charge density and a preset in ion density would step down at
        -- the first push.
        cell.NP = dens * backgr_Z
        cell.UP = DblVector(backgr_vx, backgr_vy, backgr_vz)
        cell.UE = DblVector(backgr_vx, backgr_vy, backgr_vz)
        cell.E  = DblVector(backgr_Ex0, backgr_Ey0, backgr_Ez0)
        cell.B  = DblVector(0.0, 0.0, Bz0)
        cell.Te = pic_parameters.Spitzer_Te_ref
        cell.eta = pic_parameters.resistivity
        if params.field_fn then
            params.field_fn(cell, x, y, z)
        end
    end
    end
    end

    print_mpi.print_root(proc_idx, "\n*** verification task: ", case_name, " ***\n")
    print_mpi.print_root(proc_idx, "nodes=(", nodes_x, ",", nodes_y, ",", nodes_z, ") particles=", #particle_positions,
        " tau=", tau, " steps=", steps, "\n\n")
end

return P
