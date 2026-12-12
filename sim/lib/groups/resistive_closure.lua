-- Resolve an explicit resistive closure without changing legacy deck semantics.
-- Metadata stays outside state: derived scalars must not masquerade as user input.
local P = {}
local histories = setmetatable({}, { __mode = "k" })

local function copy(value)
    if type(value) ~= "table" then return value end
    local result = {}
    for key, item in pairs(value) do result[key] = copy(item) end
    return result
end

local function same(a, b)
    if type(a) ~= type(b) then return false end
    if type(a) ~= "table" then return a == b end
    for key, item in pairs(a) do if not same(item, b[key]) then return false end end
    for key in pairs(b) do if a[key] == nil then return false end end
    return true
end

local function legacy_name(name)
    return name == "resistivity" or name == "eta_constant"
        or name == "kappa_friction" or name == "kappa_vacuum_gate"
        or (type(name) == "string" and name:match("^Spitzer") ~= nil)
end

local function legacy_values(state)
    local values = {}
    for name, value in pairs(state) do
        if legacy_name(name) then values[name] = value end
    end
    return values
end

local function fail(message)
    error("groups/resistive_closure.lua: " .. message, 0)
end

local function fields(value, allowed, label)
    if type(value) ~= "table" then fail(label .. " must be a table") end
    for key in pairs(value) do
        if not allowed[key] then fail(label .. "." .. tostring(key) .. " is not used by this branch") end
    end
end

local function choice(value, allowed, label)
    if not allowed[value] then fail(label .. " has unsupported value " .. tostring(value)) end
end

local function number(value, label, positive)
    if type(value) ~= "number" or value ~= value or value == math.huge or value == -math.huge
        or value < 0 or (positive and value == 0) then
        fail(label .. " must be a finite " .. (positive and "positive" or "nonnegative") .. " number")
    end
    return value
end

local function validate_contract(state)
    if state.case_contract == nil then return end
    local c = state.case_contract
    fields(c, { electrons=true, resistive_closure=true, hypercorrection=true }, "state.case_contract")
    choice(c.electrons, { cold=true, thermal=true, isothermal=true }, "state.case_contract.electrons")
    choice(c.resistive_closure, { none=true, ohmic_constant=true, ohmic_spitzer=true,
        kappa_friction=true }, "state.case_contract.resistive_closure")
    choice(c.hypercorrection, { off=true, on=true }, "state.case_contract.hypercorrection")
end

local function validate_explicit(state)
    local c = state.resistive_closure
    if type(c) ~= "table" then fail("state.resistive_closure must be a table") end
    choice(state.electrons, { cold=true, thermal=true }, "state.electrons")
    choice(c.model, { none=true, ohmic=true, kappa_friction=true }, "state.resistive_closure.model")
    local allowed = { model=true }
    if c.model == "ohmic" then
        allowed.eta_law, allowed.stability_policy = true, true
        choice(c.eta_law, { constant=true, spitzer_scaled=true }, "state.resistive_closure.eta_law")
        if c.eta_law == "constant" then
            allowed.eta = true
            number(c.eta, "state.resistive_closure.eta")
        else
            allowed.eta_ref, allowed.floor_mult, allowed.ceiling_mult = true, true, true
            allowed.temperature_smoothing_passes = true
            number(c.eta_ref, "state.resistive_closure.eta_ref")
            local floor = number(c.floor_mult, "state.resistive_closure.floor_mult")
            local ceiling = number(c.ceiling_mult, "state.resistive_closure.ceiling_mult")
            if floor > ceiling or (c.eta_ref > 0 and floor == ceiling) then
                fail("SpitzerScaled requires floor_mult < ceiling_mult at nonzero eta_ref")
            end
            local passes = number(c.temperature_smoothing_passes,
                "state.resistive_closure.temperature_smoothing_passes")
            if passes % 1 ~= 0 then fail("temperature_smoothing_passes must be an integer") end
            if state.electrons == "cold" then fail("SpitzerScaled requires thermal electrons") end
        end
    elseif c.model == "kappa_friction" then
        allowed.kappa, allowed.density_gate, allowed.stability_policy = true, true, true
        number(c.kappa, "state.resistive_closure.kappa")
        choice(c.density_gate, { off=true, near_floor=true }, "state.resistive_closure.density_gate")
    end
    fields(c, allowed, "state.resistive_closure")
    if c.model ~= "none" then
        choice(c.stability_policy, { cap_current=true, reject_on_exceed=true },
            "state.resistive_closure.stability_policy")
    end

    local profile = state.rarefied_thermal_profile
    if state.electrons == "cold" then
        if profile ~= nil then fail("cold electrons do not accept a rarefied_thermal_profile") end
        if state.electron_thermal_diffusivity ~= nil and state.electron_thermal_diffusivity ~= 0 then
            fail("cold electrons cannot use electron_thermal_diffusivity")
        end
    else
        fields(profile, { mode=true, temperature_K=true }, "state.rarefied_thermal_profile")
        choice(profile.mode, { reference_hold=true, no_reference_hold=true },
            "state.rarefied_thermal_profile.mode")
        if profile.mode == "reference_hold" then
            number(profile.temperature_K, "state.rarefied_thermal_profile.temperature_K", true)
        elseif profile.temperature_K ~= nil then
            fail("no_reference_hold does not read temperature_K")
        end
        if c.model == "ohmic" then
            local required = c.eta_law == "constant" and "no_reference_hold" or "reference_hold"
            if profile.mode ~= required then
                fail("Ohmic." .. c.eta_law .. " requires rarefied_thermal_profile.mode=" .. required)
            end
        end
    end
end

-- Called before schema/physics fill any values, and again after wrappers have
-- finished. A late conflicting write is distinguishable from a derived scalar.
function P.validate_input(state)
    local history = histories[state]
    if not history then
        history = { stated=legacy_values(state), explicit=state.resistive_closure ~= nil }
        histories[state] = history
    end
    validate_contract(state)
    if state.resistive_closure == nil then
        if history.explicit then fail("removing resistive_closure changes format; select model='none' instead") end
        if state.rarefied_thermal_profile ~= nil then
            fail("rarefied_thermal_profile requires an explicit resistive_closure")
        end
        return
    end
    local conflicts = {}
    for name in pairs(history.stated) do conflicts[name] = true end
    for name, value in pairs(legacy_values(state)) do
        if not history.derived or history.derived[name] ~= value then conflicts[name] = true end
    end
    local names = {}
    for name in pairs(conflicts) do names[#names+1] = name end
    table.sort(names)
    if #names > 0 then
        fail("explicit resistive_closure cannot be mixed with legacy state fields: " .. table.concat(names, ", "))
    end
    validate_explicit(state)
end

-- Physics calls this after deriving the legacy scalars. Only values actually
-- produced by that call are exempt from the explicit/legacy conflict check.
function P.finish_derivation(state)
    local history = assert(histories[state], "closure input must be validated before derivation")
    history.derived = legacy_values(state)
    if state.resistive_closure ~= nil then
        local c = state.resistive_closure
        state.resistivity = c.model == "ohmic" and (c.eta or c.eta_ref) or 0.0
        history.derived.resistivity = state.resistivity
    end
end

function P.resolve(state)
    P.validate_input(state)
    local c = state.resistive_closure
    if not c then return { explicit=false } end
    local p = {
        resistivity=0.0, kappa_friction=0.0, kappa_B_ref=0.0, kappa_vacuum_gate=false,
        Spitzer_eta_floor_mult=1e-3, Spitzer_eta_ceil_mult=2.5, Spitzer_Te_smooth_passes=0,
        Spitzer_Te_ref=0.0,
    }
    local result = { explicit=true, parameters=p, kind="None", policy="CapCurrent", profile="Cold" }
    if state.electrons == "thermal" then
        local thermal = state.rarefied_thermal_profile
        result.profile = thermal.mode == "reference_hold" and "ReferenceHold" or "NoReferenceHold"
        p.Spitzer_Te_ref = thermal.temperature_K or 0.0
    end
    if c.model == "ohmic" then
        p.resistivity = c.eta or c.eta_ref
        if c.eta_law == "constant" then result.kind = "OhmicConstant"
        else
            result.kind = "OhmicSpitzer"
            p.Spitzer_eta_floor_mult, p.Spitzer_eta_ceil_mult = c.floor_mult, c.ceiling_mult
            p.Spitzer_Te_smooth_passes = c.temperature_smoothing_passes
        end
    elseif c.model == "kappa_friction" then
        result.kind = "KappaFriction"
        p.kappa_friction, p.kappa_vacuum_gate = c.kappa, c.density_gate == "near_floor"
        if c.kappa > 0 then
            p.kappa_B_ref = number(state.B0_abs, "derived B0_abs for active kappa", true)
        end
    end
    if c.stability_policy == "reject_on_exceed" then result.policy = "RejectOnExceed" end
    -- Used by applicability and legacy numeric log readers, never as the mode
    -- selector. Changing a nested closure after derive must update this number.
    local history = histories[state]
    if history.derived then
        state.resistivity = p.resistivity
        history.derived.resistivity = state.resistivity
    end
    return result
end

local function engine_enum(name, member)
    local enum = rawget(_G, name)
    local value = enum and enum[member]
    if value == nil then
        fail("engine does not support " .. name .. "." .. member
            .. "; rebuild open-pic.exe from this working copy before using the new configuration")
    end
    return value
end

function P.install(state, resolved, set_param)
    -- A legacy deck must still work with older executables and test doubles.
    -- Modern engines get an explicit reset when this run uses the old format.
    if resolved.explicit then
        set_param("resistive_closure_kind", engine_enum("ResistiveClosureKind", resolved.kind))
        set_param("rarefied_thermal_profile", engine_enum("RarefiedThermalProfile", resolved.profile))
        set_param("resistive_stability_policy", engine_enum("ResistiveStabilityPolicy", resolved.policy))
        for name, value in pairs(resolved.parameters) do set_param(name, value) end
    elseif rawget(_G, "ResistiveClosureKind") then
        set_param("resistive_closure_kind", engine_enum("ResistiveClosureKind", "Legacy"))
        set_param("rarefied_thermal_profile", engine_enum("RarefiedThermalProfile", "Legacy"))
        set_param("resistive_stability_policy", engine_enum("ResistiveStabilityPolicy", "CapCurrent"))
    end
    local c = state.case_contract
    if c or rawget(_G, "ResistiveClosureKind") then
        if c then engine_enum("ResistiveClosureKind", "Legacy") end
        set_param("expected_electrons", c and c.electrons or "")
        set_param("expected_resistive_closure", c and c.resistive_closure or "")
        set_param("expected_hypercorrection", c and c.hypercorrection or "")
    end
    if resolved.explicit or c then
        histories[state].installed = {
            resistive_closure=copy(state.resistive_closure),
            rarefied_thermal_profile=copy(state.rarefied_thermal_profile),
            case_contract=copy(state.case_contract),
            electrons=state.electrons,
        }
    end
end

function P.assert_unchanged(state)
    local installed = histories[state] and histories[state].installed
    if not installed then return end
    for _, name in ipairs({"resistive_closure", "rarefied_thermal_profile", "case_contract", "electrons"}) do
        if not same(installed[name], state[name]) then
            fail("state." .. name .. " changed after sim_core.run; move the change before run so the log and engine agree")
        end
    end
end

function P.write_log(state, write)
    local c = state.resistive_closure
    write("resistive_configuration_format   = ", c and "explicit" or "legacy", "\n")
    write("parameter_source                = ", c and "lua_untracked" or "legacy_untracked", "\n")
    write("intent_contract                 = ", state.case_contract and "present" or "absent", "\n")
    local has_summary, summary = pcall(function() return pic_parameters.resistive_configuration_summary end)
    if has_summary and type(summary) == "string" then write(summary, "\n") end
    if c then
        -- These are the engine fields, not a second resolution of mutable state.
        for _, name in ipairs({ "resistive_closure_kind", "rarefied_thermal_profile",
                                "resistive_stability_policy" }) do
            write(name, "_id = ", tostring(pic_parameters[name]), "\n")
        end
    end
end

return P
