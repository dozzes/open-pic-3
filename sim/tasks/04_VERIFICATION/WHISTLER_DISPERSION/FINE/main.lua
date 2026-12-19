-- main.lua -- WHISTLER_DISPERSION/FINE
-- =====================================================================
-- The fine member of the pair in ../COARSE/main.lua: the same physics,
-- seed, box length and run time; h is halved (h = d_i, 89 nodes along z).
-- The header of ../COARSE/main.lua gives the theory, the seed, the
-- measurement and the reasons for the box shape and run length.
--
-- Pass criteria (tools/make_verification_report.py): both fitted
-- frequencies within 0.1 % of the scheme's discrete ones (the theory with
-- k replaced by (2/h) sin(kh/2), see ../COARSE/main.lua), and the
-- convergence order between COARSE and FINE against theory,
-- log2(error_coarse / error_fine), between 1.5 and 2.5 for both branches.
--
-- Derived parameters (same k and box as COARSE):
--   h = d_i, rounded to fit 7 wavelengths in 88 cells: 0.7197951 cm
--   tau = 0.02/Wci = 2.0879374e-08 s, the same as COARSE
--   time_steps = 500 (10/Omega_ci), save_time_steps = 10
--
-- Run: cd /d <this directory>, then open-pic.exe main.lua

package.path = package.path .. ";../../lib/?.lua;../../../../lib/?.lua"

local verify = require("verification_common")
local cgs = require("cgs")

local nodes_z = 89
local h = 0.7197950785863759
local B0 = 100.0
local n0 = 1.0e15
local mi = cgs.mp
local amp = 1.0e-6

local length_z = (nodes_z - 1) * h
local k = 2.0 * math.pi * 7.0 / length_z   -- the same 7 wavelengths as COARSE

verify.run({
    case_name = "WHISTLER_DISPERSION_FINE: h = d_i, k*d_i = 0.5",
    nodes_x = 12,
    nodes_y = 12,
    nodes_z = nodes_z,
    h = h,
    Bz0 = B0,
    backgr_dens = n0,
    backgr_mi = mi,
    time_steps = 500,
    save_time_steps = 10,
    save_whole_grid = true,

    field_fn = function(cell, x, y, z)
        cell.B.x = amp * B0 * math.cos(k * z)
        cell.B.y = amp * B0 * math.sin(k * z)
        cell.B.z = B0
    end,
})
