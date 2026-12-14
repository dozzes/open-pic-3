-- groups/params_log.lua -- Parameter logging to lua_params.txt, generalized over state.groups[].
--
-- Loops over state.groups instead of printing a fixed cloud_*/backgr_* pair
-- (field names are no longer name-prefixed) -- verification compared the
-- underlying NUMBERS against an existing case's lua_params.txt, not the file
-- layout (see project memory sim-lib-groups-design's verification section).
--
-- Call write(state, f) AFTER groups/physics.lua's derivation and particle
-- placement are done.

local P = {}

-- Stable, Lua-like representation used by the exhaustive schema dump below.
-- Keeping nil values is intentional: an unset optional setting is part of the
-- reproducibility record just as much as an explicitly selected value.
local function serialize(value)
    local kind = type(value)
    if kind == "nil" or kind == "number" or kind == "boolean" then
        return tostring(value)
    elseif kind == "string" then
        return string.format("%q", value)
    elseif kind ~= "table" then
        return "<" .. kind .. ">"
    end

    local keys = {}
    for key, _ in pairs(value) do keys[#keys + 1] = key end
    table.sort(keys, function(a, b) return tostring(a) < tostring(b) end)
    local fields = {}
    for _, key in ipairs(keys) do
        fields[#fields + 1] = "[" .. serialize(key) .. "]=" .. serialize(value[key])
    end
    return "{" .. table.concat(fields, ", ") .. "}"
end

local function write_schema_fields(w, prefix, value, schemas)
    local written = {}
    for _, fields in ipairs(schemas) do
        for _, field in ipairs(fields) do
            if not written[field.name] then
                w(prefix, field.name, " = ", serialize(value[field.name]), "\n")
                written[field.name] = true
            end
        end
    end
end

local function write_declared_configuration(w, state)
    local schema = require("state_schema")
    w("--- Complete declared configuration (state_schema.lua) ---\n")
    write_schema_fields(w, "state.", state, { schema.SCHEMA })

    -- Expanded the same way the groups are: the top-level line above serializes
    -- the whole block, this one records every field of the declared shape,
    -- defaults included.
    local field = state.magnetic_field
    write_schema_fields(w, "state.magnetic_field.", field,
        { schema.FIELD_SCHEMA_COMMON, schema.FIELD_SCHEMA_BY_SHAPE[field.shape] or {} })

    for index, group in ipairs(state.groups) do
        local prefix = string.format("state.groups[%d].", index)
        local config_schema = group.role == "beam"
            and schema.CONFIG_SCHEMA_BEAM or schema.CONFIG_SCHEMA_BACKGROUND
        write_schema_fields(w, prefix, group, { schema.GROUP_SCHEMA })
        write_schema_fields(w, prefix .. "config.", group.config,
            { schema.CONFIG_SCHEMA_COMMON, config_schema })
    end
    w("\n")
end

local function write_group(w, group, tau)
    w("  [", group.name, "]  role=", group.role,
      "  geometry=", group.config.geometry, "  macro_packing=", group.macro_packing, "\n")
    w("    mi             = ", group.mi, "  Z = ", group.Z, "\n")
    if (group.v_th or 0.0) > 0.0 then
        w("    temperature_eV = ", group.config.temperature_eV,
          "  v_th = ", group.v_th, "  cm/s  (per component)\n")
    end
    if group.role == "beam" then
        w("    particles_num  = ", group.config.particles_num, "\n")
        w("    Ma             = ", group.config.Ma, "\n")
        w("    motion         = ", group.config.motion,
          (group.config.motion == "radial") and "\n" or ("  along " .. group.config.axis .. "\n"))
        w("    Rx,Ry,Rz       = ", group.Rx, ", ", group.Ry, ", ", group.Rz, "  cm\n")
        if group.config.geometry == "cone" then
            w("    cone_tip_ratio = ", group.config.cone_tip_ratio, "\n")
        end
        w("    volume         = ", group.volume, "  cm^3\n")
        w("    density        = ", group.density, "  cm^-3\n")
        w("    Wpi            = ", group.Wpi,   "  rad/s\n")
        w("    c_Wpi          = ", group.c_Wpi, "  cm\n")
        w("    Wci            = ", group.Wci,   "  rad/s\n")
        w("    Wci*tau        = ", group.Wci * tau, "  (must be < 0.2)\n")
        w("    RL             = ", group.RL,  "  cm  (Larmor radius)\n")
        w("    Rb             = ", group.Rb,  "  cm  (magnetic braking radius)\n")
        w("    Rb1            = ", group.Rb1, "  cm  (mass-loading braking radius)\n")
        w("    Rg             = ", group.Rg,  "  cm  (gas-dynamic braking radius)\n")
        w("    Rt             = ", group.Rt,  "  cm  (actual braking radius = min(Rb,Rg))\n")
        w("    Tb             = ", group.Tb,  "  s\n")
        w("    Tg             = ", group.Tg,  "  s\n")
        w("    Tt             = ", group.Tt,  "  s\n")
        w("    Delta          = ", group.Delta, "  (magnetolaminar parameter)\n")
        w("    Eps            = ", group.Eps,   "  (epsilon = RL/Rb)\n")
        w("    W0             = ", group.W0,   "  erg  (reference kinetic energy)\n")
        w("    x,y,z          = ", group.x, ", ", group.y, ", ", group.z, "  cm\n")
        w("    center_shift_h = ", group.center_shift_x_h, ", ",
                                   group.center_shift_y_h, ", ",
                                   group.center_shift_z_h, "\n")
        w("    macro_dist     = ", group.macro_dist, "\n")
        w("    macro_per_cell = ", group.macro_on_step ^ 3,
          "  (= macro_on_step^3, at t=0)\n")
        w("    macro_num      = ", group.macro_num, "\n")
        w("    ni             = ", group.ni, "\n")
    else
        w("    density        = ", group.density, "  cm^-3  (ions)\n")
        -- What the cells actually hold, since deposition weights every ion by Z.
        -- The floor, the dump scale and the inflow boundary layers are all this
        -- number, so a log printing only the line above would describe a
        -- different run whenever Z is not one.
        w("    charge_density = ", group.charge_density or (group.density * group.Z),
          "  cm^-3  (Z * ions; what the grid holds)\n")
        w("    Wpi            = ", group.Wpi,   "  rad/s\n")
        w("    c_Wpi          = ", group.c_Wpi, "  cm  (ion inertial length)\n")
        w("    Wci            = ", group.Wci,   "  rad/s  (cyclotron frequency)\n")
        w("    Wci*tau        = ", group.Wci * tau, "  (must be < 0.1)\n")
        w("    v_abs          = ", group.v_abs, "  cm/s\n")
        w("    vx,vy,vz       = ", group.vx, ", ", group.vy, ", ", group.vz, "\n")
        w("    Bx0,By0,Bz0    = ", group.Bx0, ", ", group.By0, ", ", group.Bz0, "\n")
        w("    Ex0,Ey0,Ez0    = ", group.Ex0, ", ", group.Ey0, ", ", group.Ez0, "\n")
        w("    flow_Ma        = ", group.config.flow_Ma.x, ", ", group.config.flow_Ma.y, ", ", group.config.flow_Ma.z, "\n")
        w("    macro_dist     = ", group.macro_dist, "\n")
        w("    macro_per_cell = ", group.macro_on_step ^ 3,
          "  (= macro_on_step^3, at t=0)\n")
        w("    macro_num      = ", group.macro_num, "\n")
        w("    ni             = ", group.ni, "\n")
    end
    w("\n")
end

function P.write(state, f)
    require("resistive_closure").assert_unchanged(state)
    local w = function(...) f:write(...) end

    -- Case identification
    w("case_name                        = ", state.case_name, "\n")
    w("magnetic_field_alg               = ",
      (state.magnetic_field_alg == MagneticFieldAlg.PSTD) and "PSTD" or "FDTD", "\n")
    w("particle_shape                   = ",
      (pic_parameters.scatter_method == ScatterAlg.NGP) and "NGP"
      or ((pic_parameters.scatter_method == ScatterAlg.CompatibleQuadratic) and "CompatibleQuadratic"
          or ((pic_parameters.scatter_method == ScatterAlg.TSC) and "TSC" or "CIC")), "\n")
    w("particle_shape_requested         = ", tostring(state.scatter_alg or ScatterAlg.Standard), "\n")
    w("\n")

    w("--- Lua Configuration (from main.lua) ---\n")
    -- Each line names the value that ACTS, not the one the case stored: with
    -- the flag off the engine runs the plain Yee curl, and that is g = 0
    -- whatever weight was named; a strength of zero leaves the plain Yee curl
    -- in place however many passes were asked for and in whatever curls, so
    -- printing the stored numbers would name a smoothing the run never did.
    -- Where a value did act it is read back from the engine, whose defaults
    -- stand for whatever the case left unstated -- copying those defaults here
    -- would be a second place for them to be wrong in.
    w("isotropic_curl_enabled           = ", tostring(pic_parameters.isotropic_curl_enabled), "\n")
    w("ohm_face_B_isotropic_enabled     = ",
      tostring(pic_parameters.ohm_face_B_isotropic_enabled), "\n")
    -- The law by the name a case writes it under, not by its number: a log
    -- line reading "1" tells the reader nothing the deck did not say better.
    local law = pic_parameters.ohm_law
    w("ohm_law                          = ",
      (law == OhmLaw.Standard and "Standard")
      or (law == OhmLaw.AdjointA2 and "AdjointA2")
      or (law == OhmLaw.Pair and "Pair")
      or tostring(law), "\n")
    -- The four lines below keep the names the flags had before `ohm_law`
    -- replaced them, and are written from the law. They are an on-disk
    -- format: nine analysis programs under tools/ read this log by these
    -- names, and every finished run of series 37-43 already carries them, so
    -- renaming them would leave those records unreadable against the same
    -- programs. The law is printed above as well, so a person reads the run
    -- by its name and a program still finds what it has always parsed.
    w("ohm_edge_adjoint_enabled         = ",
      tostring(law == OhmLaw.AdjointA2 or law == OhmLaw.Pair), "\n")
    w("ohm_edge_interpolation_order     = ",
      tostring(pic_parameters.ohm_experimental_interpolation_order), "\n")
    w("ohm_edge_density_split_enabled   = ",
      tostring(pic_parameters.ohm_experimental_density_split), "\n")
    w("ohm_pair_midpoint_enabled        = ", tostring(law == OhmLaw.Pair), "\n")
    w("ohm_pair_axial_isotropy          = ", tostring(pic_parameters.ohm_pair_axial_isotropy), "\n")
    w("ohm_experimental_spectral_correction = ", tostring(pic_parameters.ohm_experimental_spectral_correction), "\n")
    w("ohm_experimental_compatible_curl = ", tostring(pic_parameters.ohm_experimental_compatible_curl), "\n")
    w("ohm_spectral_periodic_axes       = ", tostring(pic_parameters.ohm_spectral_periodic_axes), "\n")
    w("isotropic_curl_weight            = ",
      tostring(state.isotropic_curl_enabled
               and pic_parameters.isotropic_curl_weight or 0.0), "\n")
    local curl_filter_s = pic_parameters.curl_grid_filter_strength
    w("curl_grid_filter_strength        = ", tostring(curl_filter_s), "\n")
    w("curl_grid_filter_passes          = ",
      tostring(curl_filter_s ~= 0.0 and pic_parameters.curl_grid_filter_passes or 0), "\n")
    local curl_filter_sites = pic_parameters.curl_grid_filter_sites
    w("curl_grid_filter_sites           = ",
      curl_filter_s == 0.0 and "none"
      or curl_filter_sites == CurlFilterSites.Faraday and "Faraday"
      or curl_filter_sites == CurlFilterSites.Ohm and "Ohm"
      or "All", "\n")
    w("curl_grid_filter_compensated     = ",
      tostring(curl_filter_s ~= 0.0 and pic_parameters.curl_grid_filter_compensated or false), "\n")
    w("electrons                        = ", tostring(state.electrons), "\n")
    w("\n")

    -- This section is generated from the schemas rather than maintained as a
    -- second hand-written field list. Consequently every accepted setting,
    -- including defaults and nil optionals, is recorded and newly added
    -- schema fields automatically become visible in case logs.
    write_declared_configuration(w, state)
    require("resistive_closure").write_log(state, w)

    w("--- Parameters from pic_config (applied by C++) ---\n")
    -- Knobs belonging to the thermal closure, which the cold one never reads:
    -- the eta(Te) law does not run, so its smoothing and its floor go
    -- unconsulted, and the heat solver returns on the closure before it looks
    -- at chi. They are still printed, because a case that set one of them meant
    -- something by it and needs to see that it did not take. The reference
    -- temperature is not used in cold eta or thermal evolution. Grid dumps
    -- write Te in kelvin and do not divide it by this reference.
    local unread   = (state.electrons == "cold") and "  [cold: not read]" or ""
    local reference_note = (state.electrons == "cold") and "  [cold: not used in eta or thermal update]" or ""
    w("resistivity                      = ", tostring(pic_parameters.resistivity), "\n")
    -- Zero is a mode, not a temperature: it is how state.eta_constant reaches
    -- the engine, and the note says so where the number would otherwise read
    -- as a strange reference point.
    local kappa_active = (pic_parameters.kappa_friction or 0) > 0
        and (pic_parameters.kappa_B_ref or 0) > 0
    local Te_ref_note = (pic_parameters.Spitzer_Te_ref == 0.0)
                        and (kappa_active and "  [eta has density dependence from kappa; no thermal reference hold]"
                             or "  [eta(Te) law off]") or ""
    w("Spitzer_Te_ref                   = ", tostring(pic_parameters.Spitzer_Te_ref), "  K", reference_note, Te_ref_note, "\n")
    w("Spitzer_eta_floor_mult           = ", tostring(pic_parameters.Spitzer_eta_floor_mult), unread, "\n")
    -- pcall because an engine built before 2026-08-12 raises on the read, and
    -- the params log must not be able to kill the run it describes; the
    -- fallback is the value those engines hard-code.
    local has_ceil, ceil_mult = pcall(function()
        return pic_parameters.Spitzer_eta_ceil_mult
    end)
    if not has_ceil then ceil_mult = 2.5 end
    w("Spitzer_eta_ceil_mult            = ", tostring(ceil_mult), unread, "\n")
    w("electron_thermal_diffusivity     = ", tostring(pic_parameters.electron_thermal_diffusivity), unread, "\n")
    w("hyper_resistivity                = ", tostring(pic_parameters.hyper_resistivity), "\n")
    w("kappa_friction                   = ", tostring(pic_parameters.kappa_friction), "\n")
    w("kappa_B_ref                      = ", tostring(pic_parameters.kappa_B_ref), "\n")
    w("kappa_vacuum_gate                = ", tostring(pic_parameters.kappa_vacuum_gate), "\n")
    w("random_seed                      = ", tostring(pic_parameters.random_seed), "\n")
    -- The floor as the engine holds it, in the units it holds it in. The
    -- fraction the case stated is already in the declared-configuration block
    -- above; this line is the number every cell is compared against, and it is
    -- read at the end of the script, so a case that overwrote it after
    -- sim_core.run() is recorded as having run with what it overwrote.
    w("dens_cutoff                      = ", tostring(pic_parameters.dens_cutoff),
      "  cm^-3  (= state.density_floor * background density)\n")
    -- And whether that number is the floor at all: under "local_cfl" the engine
    -- works one out per cell from the local field, and the line above is then
    -- only what the divisions of Ohm's law and the heat solver clamp with.
    w("density_floor_rule               = ", tostring(state.density_floor_rule),
      (state.density_floor_rule == "local_cfl")
        and "  (per-cell Alfven CFL floor; dens_cutoff above is NOT the floor)\n"
        or  "  (that fraction floors every cell)\n")
    w("\n")

    -- Grid and time step
    w("h                = ", state.h, "\n")
    w("tau              = ", state.tau, "  (the step the PARTICLES are pushed with)\n")
    -- Both lines are written even at one substep, where the field step is tau
    -- again: a log that mentions the field step only sometimes cannot be read
    -- as an answer to the question of what the field was advanced with.
    w("field_substeps   = ", state.field_substeps,
      "  (field advances per tau)\n")
    w("field_time_integrator = ",
      (pic_parameters.field_time_integrator == FieldTimeIntegrator.SSPRK3)
        and "SSPRK3" or "MidpointPredictorCorrector", "\n")
    w("save_divb_diagnostics = ", tostring(pic_parameters.save_divb_diagnostics), "\n")
    w("save_energy_budget = ", tostring(pic_parameters.save_energy_budget), "\n")
    w("save_observer_turns = ", tostring(pic_parameters.save_observer_turns), "\n")
    if pic_parameters.save_observer_turns then
        w("observer_turn_axis = ", pic_parameters.observer_turn_axis_x, ", ",
          pic_parameters.observer_turn_axis_y, "  (cm)\n")
    end
    w("tau_field        = ", state.tau_field,
      "  (the step the FIELD is advanced with; whistler and resistive limits are weighed against it)\n")
    w("CFL_tau          = ", state.CFL_tau,     "  (FDTD wave-speed limit)\n")
    w("PSTD_tau         = ", state.PSTD_tau,    "  (Alfven CFL for PSTD)\n")
    w("Wci_tau          = ", state.Wci_tau,     "  (cyclotron period / 10)\n")
    -- Identify which historical reference is printed. PSTD multiplies the Yee
    -- reference by 4/pi^2 as a conservative spectral-envelope convention;
    -- this is not the exact mixed spectral-Faraday/Yee-Ampere frequency ratio.
    w("CFL_tau_loc      = ", state.CFL_tau_loc,
      (state.magnetic_field_alg == MagneticFieldAlg.PSTD)
          and "  (dispersive whistler limit, spectral curl)\n"
          or  "  (dispersive whistler limit, difference curl)\n")
    -- Listed even though it is infinite for cold electrons: it takes part in
    -- the min() that picks tau, so a log without it cannot be checked against
    -- the step the run actually used.
    w("CFL_tau_Pe       = ", state.CFL_tau_Pe,  "  (electron pressure wave limit)\n")
    w("\n")

    -- The mesh, per axis -- the box need not be a cube. `length_x` keeps its
    -- name: the analysis tools read it.
    w("nodes_x  = ", state.nodes_x, "   nodes_y = ", state.nodes_y,
      "   nodes_z = ", state.nodes_z, "\n")
    w("length_x = ", state.length_x, "  cm   length_y = ", state.length_y,
      "  cm   length_z = ", state.length_z, "  cm\n")
    w("\n")

    w("B0_abs       = ", state.B0_abs, "  G  (ambient field: sets V_A0, Wci, RL, Rb)\n")
    w("B_peak       = ", state.B_peak, "  G  (strongest field the plasma can reach: sets tau)\n")
    w("V_A0         = ", state.V_A0, "  cm/s\n")
    w("V_cfl_max    = ", state.V_cfl_max, "\n")
    w("V_domain_max = ", state.V_domain_max, "\n")
    w("Wci_max      = ", state.Wci_max, "\n")
    -- A case with no beam has no braking time, and the line is left out rather
    -- than filled with something that is not one.
    if state.Tt ~= nil then
        w("Tt (case)    = ", state.Tt, "  s  (min Tt over beams)\n")
    end
    w("W_ref        = ", state.W_ref, "  erg  (energy the diagnostics normalize by)\n")
    w("\n")

    w("--- Groups ---\n")
    for _, group in ipairs(state.groups) do
        write_group(w, group, state.tau)
    end

    -- Simulation duration and particle counts
    -- `braking_times` is what the case actually said in all but a handful of
    -- runs, and the box was sized off it too -- so it is logged as stated, next
    -- to the seconds it came to.
    if state.braking_times ~= nil then
        w("braking_times    = ", state.braking_times, "  (x Tt)\n")
    end
    w("duration         = ", state.duration, "  s\n")
    w("full_time_steps  = ", state.full_time_steps, "\n")
    w("time_steps       = ", pic_parameters.time_steps,
      "  (full_time_steps, unless capped by state.max_time_steps or OPENPIC_MAX_STEPS)\n")
    w("total_macro_num  = ", state.total_macro_num, "\n")

    f:flush()
end

return P
