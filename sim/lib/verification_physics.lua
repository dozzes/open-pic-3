-- verification_physics.lua -- Shared plasma-physics scale formulas
--
-- Used by sim/tasks/04_VERIFICATION/lib/verification_common.lua and the
-- 07_ZAKHAROV_COLLIMATED_FLOWS cases that require it directly.
--
-- READING GUIDE FOR STUDENTS
-- --------------------------
-- The key scales in a magnetized plasma are:
--
--   Ion plasma frequency:   Wpi = Z*e * sqrt(4*pi*n / mi)
--   Ion inertial length:    c/Wpi  (how far a wave travels in one oscillation)
--   Ion cyclotron frequency: Wci = Z*e*B / (mi*c)
--   Larmor radius:          RL = v_perp / Wci
--   Alfven speed:           V_A = B / sqrt(4*pi*n*mi)
--
-- The grid step h must resolve all these scales:
--   h <= c/Wpi   (resolve plasma oscillations)
--   h <= RL      (resolve ion orbits)
--
-- The time step tau must satisfy CFL (Courant-Friedrichs-Lewy) stability:
--   tau <= h / V_fast   where V_fast is the fastest wave in the system.

local P = {}

-- Shared scale formulas, used identically by verification_common.lua's own
-- derivation and by these functions, so verification checks the same
-- definitions production code uses elsewhere.
function P.alfven_speed(B, dens, mi)
    return B / math.sqrt(4 * math.pi * dens * mi)
end

function P.ion_plasma_frequency(Z, dens, mi)
    local cgs = require("cgs")
    return Z * cgs.e * 2 * math.sqrt(math.pi * dens / mi)
end

function P.ion_cyclotron_frequency(Z, B, mi)
    local cgs = require("cgs")
    return Z * cgs.e * B / (mi * cgs.c)
end

-- Inverse of the Ma,cloud_ions_num -> RL,Rb,Rg -> Delta chain used by the
-- groups/ pipeline's physics.lua (CLOUD BRAKING RADII AND TIMES), so a
-- case's main.lua can pick cloud_ions_num from the target (Ma, Delta)
-- instead of iterating it by hand. Takes the species/field inputs
-- explicitly (in `p`, not globals) since a case needs this result before
-- any state is set up; must stay in sync with the forward formulas there.
--
--   Rg = Rb / Ma^(2/3), Delta = (Rg/RL)^2  =>  Rb = sqrt(Delta) * Ma^(2/3) * RL
--   Rb = (1.8 * cloud_ions_num * cloud_mi * V_max^2 / B0^2)^(1/3)
--     => cloud_ions_num = Rb^3 * B0^2 / (1.8 * cloud_mi * V_max^2)
--
-- p: { backgr_mi, backgr_dens, cloud_mi, cloud_Z, Bz0, cold_electrons_enabled }
function P.cloud_ions_num_from_Ma_Delta(Ma_target, Delta_target, p)
    local cgs = require("cgs")
    local c, e, mp = cgs.c, cgs.e, cgs.mp

    local B0   = p.Bz0
    local V_A0 = P.alfven_speed(B0, p.backgr_dens, p.backgr_mi)
    local v_max = Ma_target * V_A0

    -- Larmor radius at the cloud's expansion speed; independent of cloud_ions_num.
    local RL = p.cloud_mi * v_max * c / (p.cloud_Z * e * B0)

    -- Electron thermal speed can exceed v_max only for very small Ma with
    -- warm electrons; kept for consistency with the V_max derivation used
    -- elsewhere.
    local k_B       = 1.380649e-16
    local Te_ref_eV = p.cold_electrons_enabled and 1.0e-6 or 1.0
    local Te_ref    = Te_ref_eV * 11604.5
    local V_Pe      = p.cold_electrons_enabled and 0.0 or math.sqrt(k_B * Te_ref / mp)
    local V_max     = math.max(v_max, V_A0, V_Pe)

    local Rb = math.sqrt(Delta_target) * Ma_target ^ (2.0/3.0) * RL
    return Rb^3 * B0^2 / (1.8 * p.cloud_mi * V_max^2)
end

return P
