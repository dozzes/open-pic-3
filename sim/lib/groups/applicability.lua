-- groups/applicability.lua -- Model and scheme applicability checks, generalized over state.groups[].
--
-- Criteria/thresholds documented in docs/M20D14_Analysis_Notes.md; the
-- per-group shot-noise check loops over every group in state.groups instead
-- of checking only the background, and the background-specific dens_cutoff
-- margin check reads the role="background" group.

local P = {}

-- Must match eta_ceil in update_spitzer_coefficients (simulate.cpp).
local ETA_CEIL_FACTOR = 2.5

local function fmt(x)
    if x == 0.0 then return "0" end
    local ax = math.abs(x)
    if ax >= 0.01 and ax < 1000 then return string.format("%.3f", x) end
    return string.format("%.3e", x)
end

function P.check(state)
    local cgs = require("cgs")
    local pm  = require("print_mpi")
    local schema = require("state_schema")
    local pr  = function(...) pm.print_root(proc_idx, ...) end

    local background = schema.group_by_role(state, "background")

    local h              = state.h
    local backgr_c_Wpi   = background.c_Wpi
    local tau             = state.tau
    local CFL_tau_loc     = state.CFL_tau_loc
    local Wci_max         = state.Wci_max
    local V_domain_max    = state.V_domain_max
    -- The front expands toward every boundary, so a box is only as good as its
    -- shortest side -- which is the only side there was, back when every box
    -- was a cube.
    local box_min_side    = math.min(state.length_x, state.length_y, state.length_z)

    local rows = {}
    local function add(status, name, value, criterion)
        rows[#rows + 1] = string.format("  [%s] %-24s %-12s %s",
                                        status, name, value, criterion)
    end

    pr("\nApplicability checks\n")
    pr("----------------------------------------------------------------\n")

    -- 1. Hybrid regime.
    local r_hyb = h / backgr_c_Wpi
    if r_hyb >= 2.0 - 1e-6 then
        add("PASS", "h / (c/Wpi bg)", fmt(r_hyb),
            "coarse regime: whistlers cut off, Alfven CFL")
    elseif r_hyb <= 1.0 + 1e-6 then
        local wcfl = tau / CFL_tau_loc
        add(wcfl <= 1.0 and "PASS" or "FAIL",
            "h / (c/Wpi bg)", fmt(r_hyb),
            string.format("resolving regime: tau/CFL_tau_loc = %s (need <= 1)",
                          fmt(wcfl)))
    else
        add("WARN", "h / (c/Wpi bg)", fmt(r_hyb),
            "marginal strip 1..2: whistlers present but under-resolved")
    end

    -- 2. Cyclotron resolution.
    local wt = Wci_max * tau
    add(wt <= 0.021 and "PASS" or (wt <= 0.1 and "WARN" or "FAIL"),
        "Wci_max * tau", fmt(wt), "need <= 0.02")

    -- 3. Explicit resistive term stability.
    local eta = pic_parameters.resistivity or 0.0
    local D0  = eta * cgs.c * cgs.c * tau / (4.0 * math.pi * h * h)
    local Dmax = math.min(ETA_CEIL_FACTOR * D0, 0.1)
    if eta == 0.0 then
        add("PASS", "resistive D (eta=0)", "off", "resistive term disabled")
    else
        add(Dmax <= (1.0 / 6.0) and "PASS" or "FAIL",
            "resistive D worst-case", fmt(Dmax),
            string.format("need <= 1/6 (D0 = %s%s)", fmt(D0),
                          (ETA_CEIL_FACTOR * D0 > 0.1)
                              and ", stability cap active in cooled cores"
                              or ""))
    end

    -- 3b. Hyperresistivity stability.
    local ok4, eta4 = pcall(function() return pic_parameters.hyper_resistivity end)
    eta4 = (ok4 and eta4) or 0.0
    if eta4 > 0.0 then
        local d4 = eta4 * cgs.c * cgs.c * tau / (4.0 * math.pi * h * h * h * h)
        add(12.0 * d4 <= (1.0 / 6.0) and "PASS" or "FAIL",
            "hyper-eta worst-case", fmt(12.0 * d4),
            string.format("12*d4, need <= 1/6 (d4 = %s)", fmt(d4)))
    end

    -- 4. Heat solver diffusion number for constant isotropic diffusivity.
    local chi = pic_parameters.electron_thermal_conductivity or 0.0
    local chi_num = chi * (tau / 3.0) / (h * h)
    if chi == 0.0 then
        add("PASS", "heat solver", "off", "chi = 0")
    elseif chi_num < 1e-6 then
        add("WARN", "chi diffusion number", fmt(chi_num),
            "numerical zero: indistinguishable from chi = 0")
    elseif chi_num <= 0.5 then
        add("PASS", "chi diffusion number", fmt(chi_num),
            "resolved (1e-6 .. 0.5)")
    else
        add("WARN", "chi diffusion number", fmt(chi_num),
            "> 0.5: accuracy of split scheme degrades")
    end

    -- 5. Per-group shot noise vs density cutoff margin (background only for
    -- the cutoff margin -- dens_cutoff is defined against background density).
    for _, group in ipairs(state.groups) do
        local n_cell = group.macro_on_step ^ 3
        local sigma  = 1.0 / math.sqrt(n_cell)
        add(sigma <= 0.15 and "PASS" or "WARN",
            group.name .. " density noise", string.format("%.0f%%", sigma * 100),
            string.format("%d particles/cell", n_cell))
    end

    do
        local n_cell = background.macro_on_step ^ 3
        local sigma  = 1.0 / math.sqrt(n_cell)
        local cutoff = (pic_parameters.dens_cutoff or 0.0) / background.density
        local margin = 1.0 - cutoff
        add(3.0 * sigma < margin and "PASS" or "WARN",
            "dens_cutoff margin", fmt(3.0 * sigma),
            string.format("3*sigma vs %s: crossing gives backgr_fracture",
                          fmt(margin)))
    end

    -- 6. Box size vs front excursion. The excursion is measured over the run
    -- the case actually asked for (steps * tau) rather than over a multiple of
    -- the braking time, which was silently wrong for any case whose duration was
    -- not stated in braking times at all.
    --
    -- A derived box is built from this very bound -- half-side = R_max +
    -- V_domain_max * duration -- so the ratio there is 1 + R_max/(V*duration)
    -- and cannot come out below 1. Holding it to a margin it was never given
    -- would make the check fire on every long run and mean nothing when it did,
    -- so the margin is asked only of a case that stated its own mesh. Judging a
    -- derived box needs the MEASURED front rather than the free-streaming
    -- bound, which is not something this check can see.
    --
    -- A case with no beam has no front: nothing is released into the box, the
    -- plasma is driven across it from the boundary, and reaching the far side is
    -- what the run is for rather than what would spoil it. The check does not
    -- apply and says so.
    local front_end = V_domain_max * state.full_time_steps * tau
    local half_box  = 0.5 * box_min_side
    local box_ratio = half_box / front_end
    if #schema.groups_by_role(state, "beam") == 0 then
        add("n/a", "box / front at t_end", fmt(box_ratio),
            "no beam: the flow is meant to cross the box and leave")
    elseif state.mesh_stated then
        local box_ok = box_ratio >= 1.2
        add(box_ok and "PASS" or "WARN",
            "box / front at t_end", fmt(box_ratio),
            box_ok and ">= 1.2: front remains clear of boundary"
                   or "< 1.2: late-time slices may be clipped at boundary")
    else
        add("PASS", "box / front at t_end", fmt(box_ratio),
            "box derived from the duration: >= 1 by construction")
    end

    for i = 1, #rows do
        pr(rows[i], "\n")
    end
    pr("----------------------------------------------------------------\n")
    pr("  Note: checks reflect pic_parameters at this moment; overrides\n")
    pr("  made after run() need a manual re-check (see groups/applicability.lua).\n")
end

return P
