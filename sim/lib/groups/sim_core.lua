-- groups/sim_core.lua -- Simulation initialization orchestrator, generalized over state.groups[].
--
-- Wires the groups/ modules (groups/physics, groups/init_particles,
-- groups/init_field, groups/params_log, groups/diag, groups/callbacks,
-- groups/bound_cond, groups/applicability) together, driven purely by
-- state.groups[] instead of a fixed cloud_*/backgr_* pair. A case using this
-- core sets its package.path to "...groups/?.lua;...lib/?.lua" (groups/
-- first) so require("state_schema")/require("physics")/etc. resolve to the
-- groups/ variants, while require("cgs")/require("em_field")/require("utils")/
-- require("print_mpi") still resolve to the shared, un-duplicated modules in
-- the parent lib/ directory.
--
-- ORDER MATTERS: callbacks must be registered before the grid is resized (the
-- engine may trigger boundary conditions as soon as it is), and the grid
-- must be sized before any particle placement.

local P = {}

function P.run(state)
    state = state or {}
    -- Validation happens in physics.derive_scales(), which the case must call
    -- itself before it can state the duration (see state_schema.lua);
    -- re-validating here would just repeat every warning.
    if not state.__scales_derived then
        error("groups/sim_core.lua: a case calls require(\"physics\").derive_scales(state), "
              .. "then sets state.braking_times, then calls sim_core.run(state)")
    end

    require("print_mpi")
    state.proc_idx = pic_parameters.process_idx
    local pr = print_mpi.print_root
    local function line()
        pr(state.proc_idx, "----------------------------------------------------------------\n")
    end
    local function row(name, value, unit)
        pr(state.proc_idx, string.format("  %-22s %s%s\n", name, tostring(value), unit and (" " .. unit) or ""))
    end

    pr(state.proc_idx, "\nOpenPIC setup\n")
    line()

    -- Step 1: Build the grid from the duration the case stated and finish the
    -- derivation that depends on it (group centers, background particle count).
    -- The plasma scales themselves are already in `state`, derived by the case's
    -- own physics.derive_scales() call.
    require("physics").build_domain(state)

    -- Step 1b: Register all engine callbacks, closed over this `state` --
    -- must come after physics.compute() has filled in the derived fields the
    -- callbacks read (background.macro_dist, length_x/y/z, ...).
    require("callbacks").install(state)

    local schema = require("state_schema")
    local background = schema.group_by_role(state, "background")
    local beams = schema.groups_by_role(state, "beam")

    -- Step 1c: Settle what a save step writes, from the single setting
    -- `state.grid_output` -- see the block comment in groups/state_schema.lua for
    -- the grammar. Settled here, before anything is printed, because the engine
    -- (which levels it writes) and groups/diag.lua (which files it keeps) both
    -- read the result out of `state` and must not be able to name different
    -- planes.
    local wants, why = schema.parse_grid_output(state.grid_output)
    if wants == nil then
        error("groups/sim_core.lua: state.grid_output " .. why, 0)
    end

    -- Where each written slice is cut, for the directions that did not say: the
    -- center of the first beam, or the box center in a case with no beam --
    -- which for a body in a flow is the body itself, the only place in the box
    -- worth cutting through. A direction that named its level ("z=120") keeps
    -- it, which is how a case looks at a plane the beam is not in.
    local first_beam = beams[1]
    for _, axis in ipairs({ "x", "y", "z" }) do
        if wants[axis] and wants.node[axis] == nil then
            wants.node[axis] = first_beam and first_beam[axis .. "_node"]
                               or state["center_" .. axis .. "_node"]
        end
    end

    -- Written back with every level spelled out, so the setup table below, the
    -- parameter log and the engine all name the same planes.
    state.grid_output = schema.grid_output_canonical(wants)

    row("case", state.case_name or "(unnamed)")
    row("grid", string.format("%d x %d x %d nodes,  %g x %g x %g cm",
                              state.nodes_x, state.nodes_y, state.nodes_z,
                              state.length_x, state.length_y, state.length_z))
    row("h", state.h, "cm")
    row("tau", state.tau, "s")
    row("time steps", pic_parameters.time_steps)
    -- A uniform field is fully stated by its vector; for a dipole the grid field
    -- is not uniform at all, so printing a vector there would be a fiction --
    -- what the case declared is a reference magnitude and a shape.
    local field = state.magnetic_field
    if field.shape == "uniform" then
        row("B0", string.format("(%g, %g, %g),  |B0| = %g",
                                field.B0.x, field.B0.y, field.B0.z, state.B0_abs), "G")
    elseif field.B0 ~= nil then
        -- A shape that states both fields gets both printed: the ambient one is
        -- what V_A0 and every Mach number are built from, B_ref is only what
        -- stands in the flow's way, and the two differ by orders of magnitude.
        row("B0", string.format("%s,  ambient (%g, %g, %g), |B0| = %g,  B_ref = %g",
                                field.shape, field.B0.x, field.B0.y, field.B0.z,
                                state.B0_abs, field.B_ref), "G")
    else
        row("B0", string.format("%s,  B_ref = %g", field.shape, field.B_ref), "G")
    end
    -- Printed only where it is news: everywhere else the field is strongest at
    -- infinity and this is |B0| again.
    if state.B_peak ~= state.B0_abs then
        row("B_peak", string.format("%g  (tau is sized from this, not from |B0|)",
                                    state.B_peak), "G")
    end
    row("V_A0", state.V_A0, "cm/s")
    row("c/Wpi background", background.c_Wpi, "cm")
    row("h/(c/Wpi bg)", state.h / background.c_Wpi)
    for _, group in ipairs(beams) do
        row(group.name .. " Ma", group.config.Ma)
        row(group.name .. " Delta", group.Delta)
        row(group.name .. " RL", group.RL, "cm")
        row(group.name .. " macroparticles", group.macro_num)
    end
    row("background macroparticles", background.macro_num)
    row("CFL tau", state.CFL_tau, "s")
    row("Wci tau limit", state.Wci_tau, "s")
    row("local CFL tau", state.CFL_tau_loc, "s")
    -- Which planes, and the level each is cut at -- a run whose slice misses the
    -- beam produces plausible files and no front.
    row("grid output", table.concat(state.grid_output, ", "))

    -- Step 4: Memory estimate.
    local mem_bytes = state.total_macro_num * 96
                      + state.nodes_x * state.nodes_y * state.nodes_z * 80
    row("estimated memory", math.ceil(mem_bytes/1024/1024), "MB")
    line()
    if mem_bytes > 8*1024*1024*1024 then
        pr(state.proc_idx, "WARNING: estimated memory may exceed 8 GB.\n")
        if pic_parameters.process_num == 1 then
            pr(state.proc_idx, "Proceed? [y/n] ")
            local yn = io.read()
            if (yn == "n") or (yn == "N") then return end
        end
    end

    -- Step 5: Place particles (per-group geometry dispatch).
    require("init_particles").init(state)

    -- Step 6: Initialize electromagnetic fields and electron temperature.
    pr(state.proc_idx, "\nInitializing fields\n")
    require("init_field").init(state)

    -- Step 7: Tell the C++ engine which numerical algorithms to use
    -- and set the physical normalization scales for output files.
    pic_parameters.tau                = state.tau
    -- Stated as a fraction of the background density (state_schema.lua explains
    -- what the floor decides), and turned into the absolute number the engine
    -- compares every cell against only here, where that density is known. Zero
    -- would leave the 1/n divisions of Ohm's law unguarded and one would put the
    -- whole box on the floor; neither is an experiment anyone means to run, and
    -- the engine's own binding writes the field directly, without passing the
    -- positivity check in Config::set_dens_cutoff.
    if type(state.density_floor) ~= "number"
       or state.density_floor <= 0.0 or state.density_floor >= 1.0 then
        error(string.format(
            "groups/sim_core.lua: state.density_floor = %s -- it is a fraction of "
            .. "the background density and has to lie strictly between 0 and 1",
            tostring(state.density_floor)), 0)
    end
    pic_parameters.dens_cutoff        = state.density_floor * background.density
    pic_parameters.save_all_particles = false
    -- What a save step writes, handed over exactly as the setup table printed
    -- it: the engine is told what `state.grid_output` says, re-read from the
    -- string the log carries, so it cannot be given something the log did not.
    wants = schema.parse_grid_output(state.grid_output)

    pic_parameters.save_whole_grid    = wants.volume
    pic_parameters.save_grid_x_plains = wants.x
    pic_parameters.save_grid_y_plains = wants.y
    pic_parameters.save_grid_z_plains = wants.z

    -- The one level to write in each direction. Only a direction being written
    -- has a level: for the others the engine never reads the index.
    if wants.x then pic_parameters.save_grid_x_plain_index = wants.node.x end
    if wants.y then pic_parameters.save_grid_y_plain_index = wants.node.y end
    if wants.z then pic_parameters.save_grid_z_plain_index = wants.node.z end

    pic_parameters.push_method        = ParticlePushAlg.Boris
    pic_parameters.scatter_method     = state.scatter_alg or ScatterAlg.Standard
    pic_parameters.magnetic_field_alg = state.magnetic_field_alg

    -- The engine gates the whole transported electron-energy update on this
    -- flag, so leaving it at its C++ default silently runs a finite-Te case
    -- with the local-only closure while every Lua-side quantity (resistivity,
    -- reference temperature, sound speed) is computed for finite Te. The engine
    -- keeps the boolean; which closure it stands for is `state.electrons`.
    pic_parameters.cold_electrons_enabled = state.electrons == "cold"

    pic_parameters.resistivity    = state.resistivity
    pic_parameters.Spitzer_Te_ref = state.Spitzer_Te_ref

    pic_parameters.L_scale = background.c_Wpi
    pic_parameters.T_scale = 1.0 / background.Wci
    pic_parameters.U_scale = state.V_A0
    pic_parameters.N_scale = background.density
    pic_parameters.E_scale = (state.V_A0 / state.c) * state.B0_abs
    pic_parameters.B_scale = state.B0_abs

    -- Engine parameters a case may state under their own names, forwarded only
    -- when the case actually declared one -- otherwise the engine's own default
    -- stands. Every name here is a field of P.SCHEMA, so a misspelling is
    -- reported by validation instead of quietly reaching pic_parameters: this
    -- list replaces the former free-form `pic_parameters_overrides` table, which
    -- could set anything at all and so put the whole engine outside the schema.
    local PARAMETERS_FIELDS = {
        "Spitzer_eta_floor_mult", "Spitzer_Te_ref", "kappa_friction",
        "kappa_B_ref", "hyper_resistivity", "resistivity", "random_seed",
        "isotropic_curl_enabled", "isotropic_curl_weight",
        "save_particle_diagnostics",
        "electron_thermal_conductivity",
    }
    for _, name in ipairs(PARAMETERS_FIELDS) do
        if state[name] ~= nil then pic_parameters[name] = state[name] end
    end
    if state.verbosity_level ~= nil then
        pic_config.set_verbosity_level(state.verbosity_level)
    end
    pic_parameters.save_time_steps = state.save_time_steps

    pr(state.proc_idx, "\nSetup complete\n")
    line()
    io.flush()

    -- Finalize logging, closure-captured over this `state`: called
    -- AUTOMATICALLY by the C++ engine once the ENTIRE main.lua script has
    -- finished.
    function _G.opic_finalize_logging()
        require("applicability").check(state)
        local f = io.open("lua_params.txt", "w")
        require("params_log").write(state, f)
        f:close()
    end
end

return P
