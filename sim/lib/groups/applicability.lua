-- groups/applicability.lua -- Model and scheme applicability checks, generalized over state.groups[].
--
-- Criteria/thresholds documented in docs/q4/M20D14_Analysis_Notes.md; the
-- per-group shot-noise check loops over every group in state.groups instead
-- of checking only the background, and the background-specific dens_cutoff
-- margin check reads the role="background" group.

local P = {}

-- Fallback for the ceiling multiplier in eta_ceil = min(base_eta * mult,
-- eta_stab) (update_Spitzer_coefficients, src/core/electron_model.cpp). Since
-- 2026-08-12 the engine exposes the multiplier as
-- pic_parameters.Spitzer_eta_ceil_mult and the check below reads it; this
-- constant serves only engines built before that, which hard-code it.
local ETA_CEIL_FALLBACK = 2.5

-- Two significant digits, as every other number of the startup printout.
local fmt = require("print_mpi").number

function P.check(state)
    local cgs = require("cgs")
    local pm  = require("print_mpi")
    local schema = require("state_schema")
    local pr  = function(...) pm.print_root(proc_idx, ...) end

    local background = schema.group_by_role(state, "background")

    local h              = state.h
    local backgr_c_Wpi   = background.c_Wpi
    local tau             = state.tau
    -- The step the FIELD is advanced with, tau/field_substeps. The whistler CFL
    -- and the explicit resistive diffusion are properties of the field advance,
    -- so they are weighed against this one and not against the ion step; the two
    -- are the same number unless the case asked for subcycling. Defaulted for a
    -- state built by an older library version, where tau is all there was.
    local substeps        = state.field_substeps or 1
    local tau_field       = state.tau_field or tau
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

    pr("\n  Applicability checks\n")
    pr("  --------------------------------------------------------------\n")

    -- 1. Hybrid regime.
    local r_hyb = h / backgr_c_Wpi
    if r_hyb >= 2.0 - 1e-6 then
        add("PASS", "h / (c/Wpi bg)", fmt(r_hyb),
            "coarse regime: whistlers cut off, Alfven CFL")
    elseif r_hyb <= 1.0 + 1e-6 then
        local wcfl = tau_field / CFL_tau_loc
        add(wcfl <= 1.0 and "PASS" or "FAIL",
            "h / (c/Wpi bg)", fmt(r_hyb),
            string.format("resolving regime: %s/CFL_tau_loc = %s (need <= 1)",
                          (substeps > 1) and "tau_field" or "tau", fmt(wcfl)))
    else
        add("WARN", "h / (c/Wpi bg)", fmt(r_hyb),
            "marginal strip 1..2: whistlers present but under-resolved")
    end

    -- 1b. The same whistler CFL, weighed against the rarest state the run can
    -- produce rather than the one it starts in. CFL_tau_loc scales as n/B, and
    -- check 1 evaluates it at the ambient pair (n_bg, B0) -- a pair that holds
    -- only while nothing has happened in the box. The density floor pins n from
    -- below at density_floor * n_bg, and nothing pins B from above, so what the
    -- time step actually guarantees is a ceiling on the field: a cell at the
    -- floor density satisfies its own whistler CFL up to
    -- B/B0 = CFL_tau_loc * density_floor / tau_field, and no further. Note that
    -- h cancels between the two, so a coarser mesh does not raise this number;
    -- field subcycling does, in proportion to the substep count, which is the
    -- one knob here that costs neither resolution nor particle pushes.
    --
    -- Which cells the ceiling bites depends on what a floored one is allowed
    -- to do, so it moves with freeze_empty_cell_field. Under the default, true,
    -- a floored cell is given E = 0 on every face and its field cannot move, so
    -- it carries no whistler and the cells at risk are the transition ring just
    -- outside the floor, both rarefied and still evolving. Under false the
    -- floored cells run Ohm's law on the floored density and carry a whistler
    -- like any other, and they are then exactly the cells this number is about.
    -- A magnetic piston passes 2 on its way to the stopping radius and a
    -- diamagnetic cavity wall reaches 4, so a run below 4 here is one whose own
    -- cavity will take it past the limit.
    --
    -- Passing at 4 means the wall sits at the equality, and one run says that
    -- is not enough: KI-1 (2026-08-22) held for thirty-six steps at a measured
    -- margin of 6 to 15 and ran away below 5.1, gaining more than 1.2 per step
    -- from there. Read this number against the field the case expects times
    -- five, not times one. Skipped in the coarse regime, where check 1 has
    -- already established that whistlers are cut off by the mesh.
    --
    -- All of that is arithmetic on ONE floor, so it holds only while the floor
    -- is one number. Under state.density_floor_rule = "local_cfl" the engine
    -- works a floor out per cell and it rises as B^2, which is the same
    -- inequality read the other way round: there is then no fixed density for a
    -- compressing field to leave behind, and computing this ratio from
    -- dens_cutoff would report the ceiling of a floor the run does not use.
    if r_hyb < 2.0 - 1e-6 then
        if state.density_floor_rule == "local_cfl" then
            add("n/a", "B/B0 at density floor", "local_cfl",
                "floor follows the local Alfven CFL; no fixed floor to compress")
        else
            -- The charge density, because that is what dens_cutoff was worked
            -- out from (groups/sim_core.lua): dividing by the number density
            -- would return a fraction the case never stated wherever ions carry
            -- more than one charge.
            local floor_frac = (pic_parameters.dens_cutoff or 0.0) / background.charge_density
            local B_ceiling  = CFL_tau_loc * floor_frac / tau_field
            add(B_ceiling >= 4.0 and "PASS" or (B_ceiling >= 2.0 and "WARN" or "FAIL"),
                "B/B0 at density floor", fmt(B_ceiling),
                "compression a floored cell tolerates, need >= 4")
        end
    end

    -- 2. Cyclotron resolution.
    local wt = Wci_max * tau
    add(wt <= 0.021 and "PASS" or (wt <= 0.1 and "WARN" or "FAIL"),
        "Wci_max * tau", fmt(wt), "need <= 0.02")

    -- 3. Explicit resistive term stability.
    -- pcall on the multiplier: an engine built before it existed raises on the
    -- read, and an applicability report must not be able to kill the run it
    -- describes.
    local has_ceil, ceil_mult = pcall(function()
        return pic_parameters.Spitzer_eta_ceil_mult
    end)
    if not has_ceil then ceil_mult = ETA_CEIL_FALLBACK end
    local eta = pic_parameters.resistivity or 0.0
    -- Against the field step: the resistive term reaches B only through
    -- Faraday, so what it diffuses over in one call is the substep.
    local D0  = eta * cgs.c * cgs.c * tau_field / (4.0 * math.pi * h * h)
    local Dmax = math.min(ceil_mult * D0, 0.1)
    local ok_kind, kind = pcall(function() return pic_parameters.resolved_resistive_closure end)
    local ok_kappa, kappa = pcall(function() return pic_parameters.kappa_friction end)
    local ok_B, B_ref = pcall(function() return pic_parameters.kappa_B_ref end)
    local kappa_on = (ok_kappa and (kappa or 0) > 0) and (ok_B and (B_ref or 0) > 0)
        and (not ok_kind or kind == nil or kind == "kappa_friction")
    local ok_policy, policy = pcall(function() return pic_parameters.resistive_stability_policy end)
    local reject = ok_policy and ResistiveStabilityPolicy ~= nil
        and policy == ResistiveStabilityPolicy.RejectOnExceed
    if kappa_on then
        add("INFO", "kappa eta(n)", "active", reject
            and "eta depends on local density; runtime rejects above eta_stab before gate"
            or "eta depends on local density; cap D<=0.1 before gate (not a full stability proof)")
    elseif eta == 0.0 then
        add("PASS", "resistive D (eta=0)", "off", "resistive term disabled")
    elseif reject then
        add("INFO", "resistive D", "runtime",
            "reject_on_exceed: compare cell eta to eta_stab after declared bounds")
    else
        add(Dmax <= (1.0 / 6.0) and "PASS" or "FAIL",
            "resistive D worst-case", fmt(Dmax),
            string.format("need <= 1/6 (D0 = %s%s)", fmt(D0),
                          (ceil_mult * D0 > 0.1)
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
    local chi = pic_parameters.electron_thermal_diffusivity or 0.0
    -- Each directional implicit sweep advances its axis over the whole ion
    -- step. Directional splitting composes x/y/z operators; it does not divide
    -- the elapsed time between them (see HeatSolver::solve).
    local chi_num = chi * tau / (h * h)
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
    -- the cutoff margin -- dens_cutoff is defined against the background charge
    -- density, which is what the grid holds).
    for _, group in ipairs(state.groups) do
        local n_cell = group.macro_on_step ^ 3
        local sigma  = 1.0 / math.sqrt(n_cell)
        add(sigma <= 0.15 and "PASS" or "WARN",
            group.name .. " density noise", string.format("%.0f%%", sigma * 100),
            -- A fixed physical particle lattice may have fractional sites per
            -- cell edge after mesh refinement; this is a nominal occupancy.
            string.format("%.6g particles/cell", n_cell))
    end

    do
        local n_cell = background.macro_on_step ^ 3
        local sigma  = 1.0 / math.sqrt(n_cell)
        local cutoff = (pic_parameters.dens_cutoff or 0.0) / background.charge_density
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
    pr("  --------------------------------------------------------------\n")
    pr("  Note: checks reflect pic_parameters at this moment; overrides\n")
    pr("  made after run() need a manual re-check (see groups/applicability.lua).\n")
end

return P
