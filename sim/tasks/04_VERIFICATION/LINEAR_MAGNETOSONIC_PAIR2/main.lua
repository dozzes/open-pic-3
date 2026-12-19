-- main.lua -- LINEAR_MAGNETOSONIC_PAIR2
-- =====================================================================
-- Purpose: the wave of ../LINEAR_MAGNETOSONIC/main.lua run with the Pair2
-- Ohm law (ohm_law = OhmLaw.Pair, order 2), so that its discrete
-- frequency is held at its present level just as Standard's is.
--
-- Particle operator: Pair2 with the Standard scatter runs the particles on
-- CompatibleQuadratic (Parameters::resolve_particle_operator,
-- src/config/config.h). Along the axis on which a face component lies the
-- weight is linear, along the two others quadratic (TSC); deposit and gather
-- are adjoint. The ions sit at cell centres. On the x face the x weight is
-- linear, as in CIC, and gives cos(kh/2). The y face lies on the ion's x,
-- where CIC weighs 1 and TSC weighs 3/4, 1/8, 1/8: the factor
-- Q = (3 + cos kh) / 4 enters the deposit of UP.y and the gather of E.y.
--
-- Ohm's law: on a uniform background with no current (W0 = 0), Pair2 takes
-- the four perpendicular faces with weight 1/4 each, the same cos(kh/2) as
-- Standard's four-face average; its B/n coefficient is perturbed only
-- multiplied by W0 = 0 (src/core/ohm_edge_adjoint.cpp, calc_pair2_midpoint).
--
-- Discrete relation (k along x, B0 along z):
--   (omega_d / k V_A)^2 = sinc^2(kh/2) cos^4(kh/2)
--                         + (1 - Q cos^2(kh/2))^2 / (k d_i)^2.
-- The magnetic force (UP.x -> E.y -> Faraday -> curl -> J.y -> E.x -> ion)
-- reaches the ions through x faces only, so Q enters just the last term:
-- the ion's own v x B, which the smoothed ion velocity in Ohm's law no
-- longer cancels. Q = 1 gives the Standard relation of LINEAR_MAGNETOSONIC.
-- Here (kh = 0.393, k d_i = 0.283) omega_d is 2.37 % below k V_A;
-- Standard's is 3.48 % below. A run near -3.48 % means the particles did
-- not switch to CompatibleQuadratic.
-- Pass: |omega / omega_d - 1| <= 0.5 %, so this error cannot grow
-- unnoticed. The report takes Q from the scatter line of opic_config.txt
-- and kh from h/d_i of the run (the c_Wpi column of the dumps); it also
-- prints the deviation from k V_A.
--
-- resistivity = 0 (the library default): eta would damp the wave, and the
-- relation has no damping.
--
-- Seed, amplitude, box, duration and derived parameters are those of
-- ../LINEAR_MAGNETOSONIC/main.lua: one travelling wave along +x, amp 1e-3,
-- 129 x 12 x 12 nodes, h = 1 cm, lambda = 16 cm, k d_i = 0.283,
-- tau = 2.0879374e-08 s, time_steps = 2250 (45 / Omega_ci, two periods),
-- save_time_steps = 25.
--
-- Run: cd /d <this directory>, then open-pic.exe main.lua

package.path = package.path .. ";../lib/?.lua;../../../lib/?.lua"

local verify = require("verification_common")
local physics = require("verification_physics")
local cgs = require("cgs")

local nodes_x = 129
local h = 1.0
local B0 = 100.0
local n0 = 1.0e15
local mi = cgs.mp
local amp = 1.0e-3
local k = 2.0 * math.pi / (16.0 * h)
local V_A = physics.alfven_speed(B0, n0, mi)

verify.run({
    case_name = "LINEAR_MAGNETOSONIC_PAIR2: fast wave across B0, Pair2 Ohm law, k d_i = 0.283",
    nodes_x = nodes_x,
    nodes_y = 12,
    nodes_z = 12,
    h = h,
    Bz0 = B0,
    backgr_dens = n0,
    backgr_mi = mi,
    ohm_law = OhmLaw.Pair,
    time_steps = 2250,
    save_time_steps = 25,
    save_whole_grid = true,
    save_grid_x_plains = true,
    save_grid_z_plains = false,

    density_fn = function(x, y, z)
        return n0 * (1.0 + amp * math.sin(k * x))
    end,

    velocity_fn = function(x, y, z)
        return DblVector(amp * V_A * math.sin(k * x), 0.0, 0.0)
    end,

    field_fn = function(cell, x, y, z)
        cell.B.z = B0 * (1.0 + amp * math.sin(k * x))
    end,
})
