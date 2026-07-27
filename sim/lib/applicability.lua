-- applicability.lua -- Model and scheme applicability checks
--
-- Prints a PASS/WARN/FAIL table of the dimensionless numbers that bound
-- the validity of an OpenPIC run. The criteria and thresholds are the
-- ones established in docs/M20D14_Analysis_Notes.md (2026-07):
--
--   1. Hybrid regime           two valid regimes (literature convention,
--      see docs/Hybrid_Condition_h_gt_cWpi.md and the Analysis Notes
--      entry of 2026-07-10 on the literature status of h > 2*d_i):
--        coarse    h >= 2*c/Wpi -- whistler branch cut off by the grid,
--                  Alfven CFL sets tau (OpenPIC's historical default);
--        resolving h <= c/Wpi   -- whistlers represented, tau must obey
--                  the dispersive CFL (CFL_tau_loc), which physics.lua
--                  includes in its min() automatically;
--      the strip c/Wpi < h < 2*c/Wpi is marginal (whistlers present but
--      poorly resolved) -> WARN.
--   2. Cyclotron resolution    Wci_max * tau <= 0.02
--   3. Explicit resistive term D = eta*c^2*tau/(4*pi*h^2), with the
--      eta(Te) ceiling (2.5*eta0, see update_spitzer_coefficients in
--      simulate.cpp) the worst case is 2.5*D and must stay <= 1/6
--   4. Heat solver             effective per-step diffusion number
--      chi*(tau/3)/h^2 * 100 (the Te/eta clamp saturates at 100);
--      below ~1e-6 chi is a numerical zero, above ~0.5 accuracy suffers
--   5. Particle shot noise     sigma_n/n = 1/sqrt(N_per_cell) against
--      the dens_cutoff margin (backgr_fracture warnings appear when
--      noise excursions cross the cutoff)
--   6. Box size                the front reaches the boundary at
--      t_end by construction; late-time diagnostics are clipped
--
-- Called automatically via opic_finalize_logging() (sim_core.lua), which the
-- C++ engine invokes once the WHOLE main.lua script has finished executing --
-- including any pic_parameters overrides a case makes AFTER run() returns
-- (resistivity, chi, time_steps, etc.). No case needs to re-check by hand;
-- this always reflects the parameters actually used by the simulation.

local P = {}

-- Must match eta_ceil in update_spitzer_coefficients (simulate.cpp).
local ETA_CEIL_FACTOR = 2.5

local function fmt(x)
    if x == 0.0 then return "0" end
    local ax = math.abs(x)
    if ax >= 0.01 and ax < 1000 then return string.format("%.3f", x) end
    return string.format("%.3e", x)
end

function P.check()
    local cgs = require("cgs")
    local pm  = require("print_mpi")
    local pr  = function(...) pm.print_root(proc_idx, ...) end

    local rows = {}
    local function add(status, name, value, criterion)
        rows[#rows + 1] = string.format("  [%s] %-24s %-12s %s",
                                        status, name, value, criterion)
    end

    pr("\nApplicability checks\n")
    pr("----------------------------------------------------------------\n")

    -- 1. Hybrid regime: two valid regimes (see header). Small epsilon:
    -- h is often set to exactly 2*c/Wpi or exactly c/Wpi (h_override).
    local r_hyb = h / backgr_c_Wpi
    if r_hyb >= 2.0 - 1e-6 then
        add("PASS", "h / (c/Wpi bg)", fmt(r_hyb),
            "coarse regime: whistlers cut off, Alfven CFL")
    elseif r_hyb <= 1.0 + 1e-6 then
        -- Resolving regime: legitimate iff tau obeys the dispersive
        -- whistler CFL. physics.lua puts CFL_tau_loc into its min() with
        -- a 0.2 safety factor, but tau can be overridden -- verify.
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

    -- 3. Explicit resistive term stability. The Spitzer eta(Te) scaling
    -- can raise eta in adiabatically cooled cores up to the code ceiling
    -- eta_ceil = min(2.5*eta0, 0.1*4*pi*h^2/(c^2*tau)) -- the second term
    -- is the stability cap itself, so the worst case is D <= max(D0, 0.1).
    -- Must match update_spitzer_coefficients in simulate.cpp.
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

    -- 3b. Hyperresistivity stability. Effective damping of the discrete
    -- Laplacian peaks at |Lap|max = 12/h^2 (3D), so the worst-case diffusion
    -- number is 12*d4 with d4 = eta4*c^2*tau/(4*pi*h^4); explicit scheme
    -- needs it <= 1/6 (i.e. d4 <= ~0.014). pcall: the field only exists in
    -- binaries built after 2026-07-04.
    local ok4, eta4 = pcall(function() return pic_parameters.hyper_resistivity end)
    eta4 = (ok4 and eta4) or 0.0
    if eta4 > 0.0 then
        local d4 = eta4 * cgs.c * cgs.c * tau / (4.0 * math.pi * h * h * h * h)
        add(12.0 * d4 <= (1.0 / 6.0) and "PASS" or "FAIL",
            "hyper-eta worst-case", fmt(12.0 * d4),
            string.format("12*d4, need <= 1/6 (d4 = %s)", fmt(d4)))
    end

    -- 4. Heat solver diffusion number (with the x100 clamp saturated).
    local chi = pic_parameters.electron_thermal_conductivity or 0.0
    local chi_num = chi * (tau / 3.0) / (h * h) * 100.0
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

    -- 5. Background shot noise vs density cutoff margin.
    local n_cell = backgr_parts_on_step ^ 3
    local sigma  = 1.0 / math.sqrt(n_cell)
    local cutoff = (pic_parameters.dens_cutoff or 0.0) / backgr_dens
    local margin = 1.0 - cutoff
    add(sigma <= 0.15 and "PASS" or "WARN",
        "bg density noise", string.format("%.0f%%", sigma * 100),
        string.format("%d particles/cell", n_cell))
    add(3.0 * sigma < margin and "PASS" or "WARN",
        "dens_cutoff margin", fmt(3.0 * sigma),
        string.format("3*sigma vs %s: crossing gives backgr_fracture",
                      fmt(margin)))

    -- 6. Box size vs front excursion. The grid is sized so the perturbed
    -- region reaches the boundary at t_end: the last part of the run has
    -- the front within a few cells of the absorbing wall.
    local front_end = V_domain_max * break_times * Tt
    local half_box  = 0.5 * length_x
    local box_ratio = half_box / front_end
    add(box_ratio >= 1.2 and "PASS" or "WARN",
        "box / front at t_end", fmt(box_ratio),
        "< 1.2: late-time slices clipped at boundary")

    for i = 1, #rows do
        pr(rows[i], "\n")
    end
    pr("----------------------------------------------------------------\n")
    pr("  Note: checks reflect pic_parameters at this moment; overrides\n")
    pr("  made after run() need a manual re-check (see applicability.lua).\n")
end

return P
