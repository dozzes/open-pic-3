-- groups/callbacks.lua -- Engine callback functions, generalized over state.groups[].
--
-- Closes over `state` (no config globals). Background-flow inflow reads its
-- config from the role="background" group instead of state.backgr_*. The
-- boundary-kind dispatch in on_set_boundary_group_NP/UP works generically
-- because it queries the ENGINE's own group.boundary_kind, not a lua-side
-- name.

local P = {}

function P.install(state)
    local schema = require("state_schema")
    local background = schema.group_by_role(state, "background")

    local enable_callback_trace = false

    local function trace_callback(name)
        if enable_callback_trace then
            print_mpi.print_root(proc_idx, "\t\t" .. name .. "\n")
        end
    end

    -- ========================================================================
    -- BACKGROUND INFLOW (see bound_cond.lua for the full physical rationale)
    -- ========================================================================
    -- Starts at the t=0 lattice's x phase, not at zero; filled in on first
    -- use, once the group's derived fields exist. Injected planes stand at
    -- edge + (inflow_accum mod macro_dist), but axis_lattice phased the
    -- initial lattice on the beam origin, so its first site is at
    -- edge + phase with phase in [dist/4, 3*dist/4). With a zero start every
    -- injected plane sat `phase` short of the drifting initial lattice. Both
    -- lattices are internally exact, so the whole error is their single
    -- seam: a gap of dist + phase where dist belongs, i.e. phase/dist of one
    -- plane's density missing, convecting with the flow for the rest of the
    -- run. At macro_on_step = 5 and phase = dist/2 that is a 10 % hole in
    -- one cell's density -- the moving furrow found in the MA6 BG2 case.
    local inflow_accum       = nil
    local inflow_warned      = false
    local inflow_lost_warned = false

    -- Planes that are due but have not been created yet, each held as the x it is
    -- meant to occupy at the end of the current step. See the birth rule in
    -- inject_background_particles() for why a plane can have to wait.
    local inflow_pending = {}

    -- How far x lies past the inflow face, so that both flow directions can be
    -- judged by the same comparisons.
    local function inflow_depth(x)
        return (background.vx >= 0.0) and x or (state.length_x - x)
    end

    -- The y and z sites are the initial load's, asked of the module that placed
    -- it (init_particles.axis_lattice) and phased on the same origin. A plane
    -- laid out on a lattice of its own would send a density seam convecting
    -- through the box; one clipped differently at the walls would refill the box
    -- at a different density than it started with.
    local function add_inflow_plane_x(x)
        local origin     = state.lattice_origin
        local macro_dist = background.macro_dist
        local axis_lattice = require("init_particles").axis_lattice
        local first_y, sites_y = axis_lattice(origin.y, state.length_y,
                                              background.particle_boundary_width_y, macro_dist)
        local first_z, sites_z = axis_lattice(origin.z, state.length_z,
                                              background.particle_boundary_width_z, macro_dist)

        local group_id = pic_particle_groups:get_group(background.name).id
        local vx = background.vx or 0.0
        local vy = background.vy or 0.0
        local vz = background.vz or 0.0
        for jy = 0, sites_y - 1 do
        for jz = 0, sites_z - 1 do
            pic_particles:add(group_id, x,
                              first_y + jy * macro_dist,
                              first_z + jz * macro_dist,
                              vx, vy, vz, background.ni)
        end
        end
    end

    local function inject_background_particles()
        -- One rank creates the replacement background, and it has to be one.
        -- Every rank runs this whole script, and pic_particles:add() appends
        -- whatever it is given without asking whose particle it is -- unlike the
        -- indexed placement, which drops indices the rank does not own. Without
        -- this line each rank would lay down the same plane and the refilled
        -- density would come out multiplied by the number of ranks.
        --
        -- The price is balance: over a long driven run the whole replacement
        -- population ends up on rank 0 while the others only lose particles.
        -- Paying it here is deliberate until the ownership rule moves into
        -- add() itself, where it belongs (see Particles::add).
        if pic_parameters.process_idx ~= 0 then return end

        if not (background.macro_dist and background.vx and background.ni) then return end
        if background.macro_dist <= 0.0 or background.ni <= 0.0 then return end

        local vx_abs = math.abs(background.vx)
        if vx_abs <= 0.0 then return end

        -- See the declaration comment: the accumulator opens at the phase the
        -- initial lattice actually has, asked of the same axis_lattice call
        -- that placed it, so the first injected plane continues that lattice
        -- instead of starting one of its own.
        if inflow_accum == nil then
            local axis_lattice = require("init_particles").axis_lattice
            local edge    = background.particle_boundary_width_x or state.h
            local first_x = axis_lattice(state.lattice_origin.x, state.length_x,
                                         edge, background.macro_dist)
            inflow_accum = math.fmod(inflow_depth(first_x) - edge,
                                     background.macro_dist)
            if inflow_accum < 0.0 then
                inflow_accum = inflow_accum + background.macro_dist
            end
        end

        if (background.vy ~= 0.0 or background.vz ~= 0.0) and not inflow_warned then
            print_mpi.print_root(proc_idx,
                "WARNING: inflow replenishment handles X-direction only.\n")
            inflow_warned = true
        end

        local x_sign     = (background.vx >= 0.0) and 1.0 or -1.0
        local step_shift = x_sign * vx_abs * pic_parameters.tau

        -- A plane still waiting to be created belongs to the upstream lattice and
        -- keeps travelling with it, so carry it one more step on paper.
        for i = 1, #inflow_pending do
            inflow_pending[i] = inflow_pending[i] + step_shift
        end

        -- inflow_accum is advanced before its phase is read, so `residual` is the
        -- lattice phase at the END of this step, and x_in + residual is where the
        -- newest plane belongs once this step's push has been applied.
        inflow_accum = inflow_accum + vx_abs * pic_parameters.tau
        if inflow_accum >= background.macro_dist then
            local planes   = math.floor(inflow_accum / background.macro_dist)
            local residual = inflow_accum - planes * background.macro_dist
            local edge     = background.particle_boundary_width_x or state.h
            local x_in     = (background.vx >= 0.0) and edge or (state.length_x - edge)

            for plane = (planes - 1), 0, -1 do
                inflow_pending[#inflow_pending + 1] =
                    x_in + x_sign * (residual + plane * background.macro_dist)
            end
            inflow_accum = residual
        end

        -- A plane is created one step's push short of where it belongs, so that
        -- the mover then puts it exactly there; injecting it at its end-of-step
        -- position instead would offset the new lattice from the old one by one
        -- step's travel and send a density seam convecting through the box.
        --
        -- That birth point can fall inside the boundary strip, and the engine
        -- deletes any particle whose home cell is the first or the last one on
        -- the very step it appears (check_particle.cpp, guard_cells = 1). Such a
        -- plane is not injected at all: the box silently loses the plasma it was
        -- owed, which is how a fast flow used to drain its own background. So
        -- nothing is created there. The plane stays on paper, drifts in with the
        -- lattice, and is born a step or two later at the position it should
        -- have by then, at full strength and with no phase error.
        --
        -- The window is the engine's, one cell at each face, and not the group's
        -- `particle_boundary_width_x`: the latter says where the lattice starts,
        -- which may be further in, but a particle between the two is alive.
        local guard    = state.h
        local live_min = guard
        local live_max = state.length_x - guard

        local still_pending = {}
        for i = 1, #inflow_pending do
            local x_end   = inflow_pending[i]
            local x_birth = x_end - step_shift
            local depth   = inflow_depth(x_birth)

            if depth >= live_min and depth < live_max then
                add_inflow_plane_x(x_birth)
            elseif depth < live_min then
                still_pending[#still_pending + 1] = x_end
            elseif not inflow_lost_warned then
                -- Only reachable if the flow crosses the whole box while a plane
                -- waits, i.e. v*tau is of the order of the box length.
                print_mpi.print_root(proc_idx, string.format(
                    "WARNING: inflow plane skipped the box in one step (x = %.4g cm); check tau and the flow speed.\n",
                    x_birth))
                inflow_lost_warned = true
            end
        end
        inflow_pending = still_pending
    end

    -- ========================================================================
    -- WARM BACKGROUND: OPEN FACES AS IN HYBRID-VPIC
    -- ========================================================================
    -- The injector of Hybrid-VPIC (sample/dipole-K/dipole-2d.cxx,
    -- begin_particle_injection): every boundary cell of every face takes in the
    -- one-sided flux of the drifting Maxwellian, the fraction of a particle is
    -- carried to the next step, and a particle is born on the face. The flux is
    -- the same in every cell of a face, so one carry per face serves all its cells.
    -- The face is the edge of the live region (check_particle.cpp, guard_cells = 1);
    -- the engine keeps x < L - h, hence the born-inside offset at the upper faces.
    -- Rank 0 only, for the reason given in inject_background_particles().
    local warm_carry = { 0.0, 0.0, 0.0, 0.0, 0.0, 0.0 }

    local function inject_warm_background()
        if pic_parameters.process_idx ~= 0 then return end

        local thermal  = require("thermal")
        local rand     = math.random
        local sigma    = background.v_th
        local h        = state.h
        local group_id = pic_particle_groups:get_group(background.name).id
        local hi       = { x = state.length_x - h * (1.0 + 1e-9),
                           y = state.length_y - h * (1.0 + 1e-9),
                           z = state.length_z - h * (1.0 + 1e-9) }
        local cells    = { x = math.floor(state.length_x / h + 0.5) - 2,
                           y = math.floor(state.length_y / h + 0.5) - 2,
                           z = math.floor(state.length_z / h + 0.5) - 2 }
        local drift    = { x = background.vx, y = background.vy, z = background.vz }
        local axes     = { "x", "y", "z" }

        local face = 0
        for a = 1, 3 do
            local n_axis = axes[a]
            local t1, t2 = axes[a % 3 + 1], axes[(a + 1) % 3 + 1]
            for _, side in ipairs({ 1.0, -1.0 }) do  -- +1: low face, inward normal +axis
                face = face + 1
                local u     = side * drift[n_axis]
                local total = warm_carry[face] + thermal.flux_density(background.density, u, sigma)
                              * h * h * pic_parameters.tau / background.ni
                local count = math.floor(total)
                warm_carry[face] = total - count
                for i1 = 1, cells[t1] do
                for i2 = 1, cells[t2] do
                for _ = 1, count do
                    local p, v = {}, {}
                    p[n_axis] = (side > 0.0) and h or hi[n_axis]
                    p[t1]     = (i1 + rand()) * h
                    p[t2]     = (i2 + rand()) * h
                    v[n_axis] = side * thermal.flux_normal_speed(u, sigma, rand)
                    v[t1]     = drift[t1] + sigma * thermal.gaussian(rand)
                    v[t2]     = drift[t2] + sigma * thermal.gaussian(rand)
                    pic_particles:add(group_id, p.x, p.y, p.z, v.x, v.y, v.z, background.ni)
                end
                end
                end
            end
        end
    end

    -- The background is refilled one way or the other, never both: the planes
    -- carry only the upstream flux of a cold flow, the faces carry the whole
    -- flux of a warm one, so both together would count the upstream flux twice.
    local function replenish_background()
        if (background.v_th or 0.0) > 0.0 then
            inject_warm_background()
        else
            inject_background_particles()
        end
    end

    -- ========================================================================
    -- CHECKPOINT (src/io/checkpoint.h)
    -- ========================================================================

    -- What this script carries from one step into the next, beyond the grid
    -- and the particles the engine saves itself: the inflow phase of a moving
    -- background and the planes still waiting to enter, and the run-once flags
    -- and the live table of the diagnostics. The engine re-runs the script on
    -- resume, which rebuilds everything else, then hands this text back.
    -- %q writes floats in hexadecimal, so the inflow phase comes back exactly.
    local function literal(v)
        if type(v) == "table" then
            local items = {}
            for i = 1, #v do items[i] = literal(v[i]) end
            return "{" .. table.concat(items, ",") .. "}"
        end
        return string.format("%q", v)
    end

    function opic_checkpoint_save()
        local diag   = require("diag")
        local fields = {
            "inflow_accum = "          .. literal(inflow_accum),
            "inflow_warned = "         .. literal(inflow_warned),
            "inflow_lost_warned = "    .. literal(inflow_lost_warned),
            "inflow_pending = "        .. literal(inflow_pending),
            "floor_announced = "       .. literal(diag.floor_announced),
            "warm_carry = "            .. literal(warm_carry),
        }
        -- Files that grow row by row; the engine cuts them back to their length
        -- at the checkpoint, so steps a crashed session made after it are not
        -- listed twice.
        local appended = { "energy.txt" }
        return { state = "return {" .. table.concat(fields, ", ") .. "}", appended_files = appended }
    end

    function opic_checkpoint_restore(text)
        local chunk, err = load(text, "checkpoint", "t", {})
        if not chunk then error("checkpoint: the script state does not parse: " .. err) end
        local s    = chunk()
        local diag = require("diag")
        inflow_accum               = s.inflow_accum
        inflow_warned              = s.inflow_warned
        inflow_lost_warned         = s.inflow_lost_warned
        inflow_pending             = s.inflow_pending
        -- A checkpoint written before the engine stopped measuring the cavity
        -- wall itself also carries that observer's fields; they are ignored.
        diag.floor_announced       = s.floor_announced
        -- A checkpoint from before warm ions existed has no warm_carry.
        if s.warm_carry ~= nil then warm_carry = s.warm_carry end
    end

    -- ========================================================================
    -- ITERATION CALLBACKS
    -- ========================================================================

    function on_iteration_begin()
        replenish_background()
    end

    function on_iteration_end()
        local t  = pic_parameters.current_time_step
        local st = pic_parameters.save_time_steps

        if t == 1 then require("utils").ensure_dir("diag") end

        -- The engine writes a frame on every st-th step AND on the last one,
        -- whatever the last one is (Config::is_on_save_step). That second clause
        -- has to be repeated here rather than approximated by the multiples: a
        -- run whose length is not a multiple of st -- every short setup run, and
        -- any run cut short by OPENPIC_MAX_STEPS -- would otherwise end with the
        -- engine writing the frame the run is actually read from and nothing
        -- here collecting it. It would stay loose in the case directory,
        -- unarchived, and energy.txt would stop a step early.
        --
        -- The first step is ours alone: the engine saves no frame there, but a
        -- row of energies from before anything has moved is what every later row
        -- is judged against.
        if (t == 1) or (t % st == 0) or (t == pic_parameters.time_steps) then
            require("diag").on_step(t, st, state)
        end
    end

    -- There is no on_particles_moved_half_time here, and the engine asks for
    -- none. The half-step move and the scatter are one pass over the particles
    -- (sim_loop.cpp, move_particles_half_time): by the time that pass returns,
    -- every particle's charge and momentum are already in the thread buffers,
    -- so a hook at that point could change a particle and not the density the
    -- fields are then solved from. A hook that cannot be honoured is worse than
    -- an absent one (docs/audits/Code_Audit_2026-09-05.md, 3). What a case wants to do
    -- to particles before they are weighed belongs in on_iteration_begin.

    function on_particles_moved_full_time()
        trace_callback("on_particles_moved_full_time")
    end

    -- ========================================================================
    -- BOUNDARY CONDITION CALLBACKS
    -- ========================================================================

    function on_set_boundary_NP()
        trace_callback("on_set_boundary_NP")
        require("bound_cond").nonperturbed_flow_NP(pic_grid, background)
    end

    function on_set_boundary_group_NP(grid, group_name)
        trace_callback("on_set_boundary_group_NP")
        local bc    = require("bound_cond")
        local group = pic_particle_groups:get_group(group_name)
        if group.boundary_kind == BoundaryKind.FlowBackground then
            bc.nonperturbed_flow_NP(grid, background)
        else
            bc.nonperturbed_grp_NP(grid)
        end
    end

    function on_set_boundary_UP()
        trace_callback("on_set_boundary_UP")
        require("bound_cond").nonperturbed_flow_UP(pic_grid, background)
    end

    function on_set_boundary_group_UP(grid, group_name)
        trace_callback("on_set_boundary_group_UP")
        local bc    = require("bound_cond")
        local group = pic_particle_groups:get_group(group_name)
        if group.boundary_kind == BoundaryKind.FlowBackground then
            bc.nonperturbed_flow_UP(grid, background)
        else
            bc.nonperturbed_grp_UP(grid)
        end
    end

    function on_set_boundary_UE()
        trace_callback("on_set_boundary_UE")
        require("bound_cond").nonperturbed_UE(pic_grid)
    end

    function on_set_boundary_Te()
        trace_callback("on_set_boundary_Te")
        require("bound_cond").nonperturbed_Te(pic_grid)
    end

    function on_set_boundary_eta()
        trace_callback("on_set_boundary_eta")
        require("bound_cond").nonperturbed_eta(pic_grid)
    end

    function on_set_boundary_EF()
        trace_callback("on_set_boundary_EF")
        require("bound_cond").nonperturbed_EF(pic_grid)
    end

    function on_set_boundary_MF()
        trace_callback("on_set_boundary_MF")
        require("bound_cond").nonperturbed_MF(pic_grid)
    end
end

return P
