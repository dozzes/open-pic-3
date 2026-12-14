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

-- Every write into the engine's parameter object goes through here.
--
-- The libraries under sim/lib are read from disk on every run while the engine
-- is frozen in the binary, so a parameter one side knows and the other does not
-- means nothing but a stale build. sol2 reports that as a failure of its own
-- machinery ("no defined new_index operation on usertype") on whichever line
-- happens to touch the parameter first, which names neither the parameter nor
-- the remedy. Catching the write lets the message say both.
local function set_param(name, value)
    local ok, err = pcall(function() pic_parameters[name] = value end)
    if ok then return end
    error(string.format(
        "groups/sim_core.lua: the engine has no parameter %s -- open-pic.exe was "
        .. "built before it existed, rebuild it from this working copy (sol2 "
        .. "said: %s)", tostring(name), tostring(err)), 0)
end

function P.run(state)
    state = state or {}
    -- Validation happens in physics.derive_scales(), which the case must call
    -- itself before it can state the duration (see state_schema.lua);
    -- re-validating here would just repeat every warning.
    if not state.__scales_derived then
        error("groups/sim_core.lua: a case calls require(\"physics\").derive_scales(state), "
              .. "then sets state.braking_times, then calls sim_core.run(state)")
    end
    -- The case may have kept writing state fields between derive_scales() and
    -- here. Two kinds of write in that window do not mean what they look like:
    -- a name outside the schema, which nothing reads from now on and so is
    -- silently ignored, and a field the derivation itself was built from, whose
    -- new value reaches the engine while every derived scale and every margin in
    -- the log still describes the old one. Both are turned into errors.
    require("physics").check_post_derive_writes(state)
    local closure_module = require("resistive_closure")
    local resolved_closure = closure_module.resolve(state)

    require("print_mpi")
    state.proc_idx = pic_parameters.process_idx
    local pr = print_mpi.print_root
    local function line()
        pr(state.proc_idx, "  --------------------------------------------------------------\n")
    end
    local num = print_mpi.number
    local function row(name, value, unit)
        pr(state.proc_idx, string.format("  %-22s %s%s\n", name, num(value), unit and (" " .. unit) or ""))
    end

    -- The banner has already named the program; this and every later header
    -- share the two-space indent of the rows under them.
    pr(state.proc_idx, "\n  Setup\n")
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
    row("grid", string.format("%d x %d x %d nodes,  %s x %s x %s cm",
                              state.nodes_x, state.nodes_y, state.nodes_z,
                              num(state.length_x), num(state.length_y), num(state.length_z)))
    row("h", state.h, "cm")
    row("tau", state.tau, "s")
    -- Printed only where it is news: at one substep the field step is tau.
    if state.field_substeps > 1 then
        row("field step", string.format("%s  (%d substeps per tau)",
                                        num(state.tau_field), state.field_substeps), "s")
    end
    row("time steps", pic_parameters.time_steps)
    -- A uniform field is fully stated by its vector; for a dipole the grid field
    -- is not uniform at all, so printing a vector there would be a fiction --
    -- what the case declared is a reference magnitude and a shape.
    local field = state.magnetic_field
    if field.shape == "uniform" then
        row("B0", string.format("(%s, %s, %s),  |B0| = %s",
                                num(field.B0.x), num(field.B0.y), num(field.B0.z),
                                num(state.B0_abs)), "G")
    elseif field.B0 ~= nil then
        -- A shape that states both fields gets both printed: the ambient one is
        -- what V_A0 and every Mach number are built from, B_ref is only what
        -- stands in the flow's way, and the two differ by orders of magnitude.
        row("B0", string.format("%s,  ambient (%s, %s, %s), |B0| = %s,  B_ref = %s",
                                field.shape, num(field.B0.x), num(field.B0.y), num(field.B0.z),
                                num(state.B0_abs), num(field.B_ref)), "G")
    elseif field.shape == "coils" then
        row("B0", string.format("coils (%d),  |B| at the anchor = %s",
                                #field.coils, num(state.B0_abs)), "G")
    else
        row("B0", string.format("%s,  B_ref = %s", field.shape, num(field.B_ref)), "G")
    end
    -- Printed only where it is news: everywhere else the field is strongest at
    -- infinity and this is |B0| again.
    if state.B_peak ~= state.B0_abs then
        row("B_peak", string.format("%s  (tau is sized from this, not from |B0|)",
                                    num(state.B_peak)), "G")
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
        pr(state.proc_idx, "  WARNING: estimated memory may exceed 8 GB.\n")
        if pic_parameters.process_num == 1 then
            -- io.write is routed into the engine's console_write, which prints
            -- and flushes a partial line itself whenever no progress bar is on
            -- the terminal -- the newline-less prompt needs no flush here.
            pr(state.proc_idx, "  Proceed? [y/n] ")
            local yn = io.read()
            if (yn == "n") or (yn == "N") then return end
        end
    end

    -- Step 5: Place particles (per-group geometry dispatch).
    --
    -- The seed is set here and not at step 7 with the other parameters, because
    -- the placement below is what draws: the lattice jitter and the azimuth of
    -- every shell are random. The jitter is off unless a case asks for it, but
    -- the shell azimuth is on unless a case forbids it, and no case does, so a
    -- shell-packed group always reaches a generator. Lua 5.4 seeds its from
    -- the clock when the interpreter starts, so without this line a case placed
    -- a different set of particles on every run and could not be repeated --
    -- while the parameter log printed a seed as though it had been used.
    --
    -- The value comes from the case when it states one and from the engine's own
    -- default otherwise, read back rather than repeated here, so the two layers
    -- cannot drift apart. The rank index is deliberately NOT mixed in: every
    -- rank walks the whole placement loop and the engine keeps the particles
    -- whose global index belongs to it (utility.h), which only yields one
    -- consistent particle set if all ranks draw the same numbers.
    math.randomseed(state.random_seed or pic_parameters.random_seed)
    require("init_particles").init(state)

    -- Step 6: Initialize electromagnetic fields and electron temperature.
    pr(state.proc_idx, "\n  Initializing fields\n")
    require("init_field").init(state)

    -- Step 7: Tell the C++ engine which numerical algorithms to use
    -- and set the physical normalization scales for output files.
    set_param("tau", state.tau)
    -- How many pieces the engine cuts each half of the field advance into; the
    -- step it advances them with is state.tau_field = tau/N. Resolved from the
    -- case (a count or "auto") in physics.lua, together with tau itself, since
    -- the two are chosen against each other.
    set_param("field_substeps", state.field_substeps)
    -- Stated as a fraction of the background density (state_schema.lua explains
    -- what the floor decides), and turned into the absolute number the engine
    -- compares every cell against only here, where that density is known. Zero
    -- would leave the 1/n divisions of Ohm's law unguarded and one would put the
    -- whole box on the floor; neither is an experiment anyone means to run.
    --
    -- The engine refuses a floor at or below zero as well, but it does so at the
    -- end of the deck (Parameters::is_valid) and in terms of the absolute number
    -- computed on the line below, which is not the number the case wrote. It
    -- has nothing at all to say about a floor of one. So the fraction is judged
    -- here, where it can be named as the case stated it.
    if type(state.density_floor) ~= "number"
       or state.density_floor <= 0.0 or state.density_floor >= 1.0 then
        error(string.format(
            "groups/sim_core.lua: state.density_floor = %s -- it is a fraction of "
            .. "the background charge density and has to lie strictly between "
            .. "0 and 1",
            tostring(state.density_floor)), 0)
    end
    set_param("dens_cutoff", state.density_floor * background.charge_density)
    -- WHICH RULE the engine compares a cell against: the number just written,
    -- or the Alfven Courant condition worked out per cell from that cell's own
    -- field (state_schema.lua sets out what each one guards and what it misses).
    -- An unknown spelling raises instead of warning, because both rules are
    -- legal engine states: a typo would otherwise leave the default in place
    -- and the run would be indistinguishable, in every file it writes, from one
    -- that meant the default.
    local FLOOR_RULE = {
        min_density = GridThreshold.Min_Density,
        local_cfl   = GridThreshold.Local_CFL,
    }
    local floor_rule = FLOOR_RULE[state.density_floor_rule]
    if floor_rule == nil then
        error(string.format(
            "groups/sim_core.lua: state.density_floor_rule = %s -- it names the "
            .. "rule that sets the density floor and is \"min_density\" or "
            .. "\"local_cfl\"",
            tostring(state.density_floor_rule)), 0)
    end
    set_param("grid_threshold", floor_rule)
    -- Whether reaching that floor also stops a cell's field from moving, or
    -- only bounds the density Ohm's law divides by there; state_schema.lua sets
    -- out which reading fits which kind of emptied region. Cells inside a body
    -- are held either way, by their own flag rather than by this one.
    if type(state.freeze_empty_cell_field) ~= "boolean" then
        error(string.format(
            "groups/sim_core.lua: state.freeze_empty_cell_field = %s -- it says "
            .. "whether a floored cell keeps its field, and is true or false",
            tostring(state.freeze_empty_cell_field)), 0)
    end
    set_param("freeze_empty_cell_field", state.freeze_empty_cell_field)
    set_param("save_all_particles", false)
    -- What a save step writes, handed over exactly as the setup table printed
    -- it: the engine is told what `state.grid_output` says, re-read from the
    -- string the log carries, so it cannot be given something the log did not.
    wants = schema.parse_grid_output(state.grid_output)

    set_param("save_whole_grid",    wants.volume)
    set_param("save_grid_x_plains", wants.x)
    set_param("save_grid_y_plains", wants.y)
    set_param("save_grid_z_plains", wants.z)

    -- The one level to write in each direction. Only a direction being written
    -- has a level: for the others the engine never reads the index.
    if wants.x then set_param("save_grid_x_plain_index", wants.node.x) end
    if wants.y then set_param("save_grid_y_plain_index", wants.node.y) end
    if wants.z then set_param("save_grid_z_plain_index", wants.node.z) end

    set_param("push_method",        ParticlePushAlg.Boris)
    set_param("scatter_method",     state.scatter_alg or ScatterAlg.Standard)
    set_param("magnetic_field_alg", state.magnetic_field_alg)

    -- The engine gates the whole transported electron-energy update on this
    -- flag, so leaving it at its C++ default silently runs a finite-Te case
    -- with the local-only closure while every Lua-side quantity (resistivity,
    -- reference temperature, sound speed) is computed for finite Te. The engine
    -- keeps the boolean; which closure it stands for is `state.electrons`.
    set_param("cold_electrons_enabled", state.electrons == "cold")
    set_param("isothermal_Te", state.electrons == "isothermal" and state.Spitzer_Te_ref or 0.0)

    -- The closure's Ohm's-law terms, always sent: derive_scales() fills the
    -- resistivity and the conductivity a case does not state, and the
    -- reference temperature is derived, never declared. Holding eta constant
    -- is stated as the boolean it is; the engine's switch for it is
    -- Spitzer_Te_ref = 0 (see state_schema.lua at eta_constant).
    if not resolved_closure.explicit and state.eta_constant ~= nil and type(state.eta_constant) ~= "boolean" then
        error(string.format(
            "groups/sim_core.lua: state.eta_constant = %s -- it says whether "
            .. "the eta(Te) law is off, so true, false or nil",
            tostring(state.eta_constant)), 0)
    end
    if not resolved_closure.explicit then
        set_param("resistivity",    state.resistivity)
        set_param("Spitzer_Te_ref", (state.eta_constant or state.electrons == "isothermal") and 0.0
                                    or state.Spitzer_Te_ref)
    end
    set_param("electron_thermal_diffusivity", state.electron_thermal_diffusivity)

    -- The kappa closure's field scale, derived rather than declared. Only the
    -- product kappa*B_ref reaches the engine's formulas -- electron_model.cpp
    -- collapses it into one number, kappa_coeff = kappa*B_ref/(c*e), and
    -- apply_kappa_ion_friction forms the same product again -- so B_ref is not a
    -- knob of its own. What it is physically is the field the closure measures
    -- eta against, and that is the ambient field, on the same terms as every
    -- other scale sent below. Taking it from state.B0_abs makes kappa readable
    -- without a table: it is the factor by which resistive damping outruns the
    -- whistler at a field of B0, at every wavelength, since the k^2 of the two
    -- rates cancels.
    if not resolved_closure.explicit and state.kappa_friction ~= nil and state.kappa_friction > 0.0 then
        if state.B0_abs <= 0.0 then
            error("groups/sim_core.lua: state.kappa_friction > 0 in a case with "
                  .. "no ambient field -- the closure sets eta by comparison "
                  .. "with B0, and an unmagnetized case gives it nothing to "
                  .. "compare against", 0)
        end
        set_param("kappa_B_ref", state.B0_abs)
    end

    set_param("L_scale", background.c_Wpi)
    set_param("T_scale", 1.0 / background.Wci)
    set_param("U_scale", state.V_A0)
    -- The charge density: the grid quantity this normalizes is what deposition
    -- writes, and deposition weights every ion by Z (physics.lua).
    set_param("N_scale", background.charge_density)
    set_param("E_scale", (state.V_A0 / state.c) * state.B0_abs)
    set_param("B_scale", state.B0_abs)

    -- Engine parameters a case may state under their own names, forwarded only
    -- when the case actually declared one -- otherwise the engine's own default
    -- stands. Every name here is a field of P.SCHEMA, so a misspelling is
    -- reported by validation instead of quietly reaching pic_parameters: this
    -- list replaces the former free-form `pic_parameters_overrides` table, which
    -- could set anything at all and so put the whole engine outside the schema.
    local PARAMETERS_FIELDS = {
        "Spitzer_eta_floor_mult", "Spitzer_eta_ceil_mult",
        "Spitzer_Te_smooth_passes", "kappa_friction",
        "kappa_vacuum_gate",
        "hyper_resistivity", "random_seed",
        "field_time_integrator", "save_divb_diagnostics", "save_energy_budget",
        "isotropic_curl_enabled", "isotropic_curl_weight",
        "ohm_face_B_isotropic_enabled",
        "ohm_law",
        "ohm_experimental_interpolation_order",
        "ohm_experimental_density_split",
        "ohm_pair_axial_isotropy",
        "ohm_experimental_spectral_correction",
        "ohm_experimental_compatible_curl",
        "ohm_spectral_periodic_axes",
        "curl_grid_filter_strength", "curl_grid_filter_passes",
        "curl_grid_filter_sites", "curl_grid_filter_compensated",
        "use_filtering", "save_particle_diagnostics", "save_observer_turns",
    }
    for _, name in ipairs(PARAMETERS_FIELDS) do
        if state[name] ~= nil then set_param(name, state[name]) end
    end
    -- The background is turned about the cloud axis: the first beam's, or the
    -- box center in a case with no beam. Beams on different axes leave no one
    -- center the cavity wall is round about.
    if state.save_observer_turns then
        for _, group in ipairs(beams) do
            if group.x ~= first_beam.x or group.y ~= first_beam.y then
                error("groups/sim_core.lua: save_observer_turns needs every beam on the "
                      .. "first beam's axis, and " .. group.name .. " is off it", 0)
            end
        end
        set_param("observer_turn_axis_x", first_beam and first_beam.x or state.center_x)
        set_param("observer_turn_axis_y", first_beam and first_beam.y or state.center_y)
    end
    closure_module.install(state, resolved_closure, set_param)
    if state.verbosity_level ~= nil then
        pic_config.set_verbosity_level(state.verbosity_level)
    end
    set_param("save_time_steps", state.save_time_steps)

    pr(state.proc_idx, "\n  Setup complete\n")
    line()
    io.flush()

    -- Finalize logging, closure-captured over this `state`: called
    -- AUTOMATICALLY by the C++ engine once the ENTIRE main.lua script has
    -- finished.
    function _G.opic_finalize_logging()
        closure_module.assert_unchanged(state)
        require("applicability").check(state)
        -- One file, the same contents on every rank -- `state` is what the whole
        -- deck built and every rank built it identically. Under MPI all of them
        -- opened this name for writing at once, so N processes truncated and
        -- refilled one file with no order between them, and what survived was
        -- whatever the last writer happened to leave
        -- (docs/audits/Code_Audit_2026-09-05.md, 3). Rank 0 writes it, exactly as rank 0
        -- alone writes opic_config.txt on the engine side.
        if state.proc_idx ~= 0 then return end
        local f = io.open("lua_params.txt", "w")
        require("params_log").write(state, f)
        f:close()
    end

    -- From here on `state` is the only way to reach the engine's parameters.
    -- The script keeps running after this call returns (the engine starts the
    -- loop only once the whole deck has finished), so a direct write below
    -- run() WOULD take effect -- while lua_params.txt records what `state`
    -- says, and the run and its log would disagree. Reads still land on the
    -- real object: diagnostics and the params log go on seeing live values.
    local engine_parameters = pic_parameters
    _G.pic_parameters = setmetatable({}, {
        __index = engine_parameters,
        __newindex = function(_, name)
            error(string.format(
                "groups/sim_core.lua: pic_parameters.%s is written after "
                .. "sim_core.run(state) -- the engine is configured from "
                .. "`state`, and lua_params.txt records what `state` says, so "
                .. "this write would run one thing and log another. State the "
                .. "setting on `state` before run() (see state_schema.lua).",
                tostring(name)), 0)
        end,
    })
end

return P
