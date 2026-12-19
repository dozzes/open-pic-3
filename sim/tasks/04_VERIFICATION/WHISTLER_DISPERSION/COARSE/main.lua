-- main.lua -- WHISTLER_DISPERSION/COARSE
-- =====================================================================
-- Purpose: measure the frequencies of the two parallel branches of the
-- cold hybrid model and compare them with the dispersion relation
-- (docs/model/Hybrid_Condition_h_gt_cWpi.md, "The Parallel Whistler Branch"):
--
--   omega = V_A * k * ( sqrt(1 + (k*d_i/2)^2) +/- k*d_i/2 )
--
-- "+" is the whistler, "-" the ion-cyclotron wave. At k*d_i = 0.5:
-- 0.6404 and 0.3904 Omega_ci.
--
-- Seed: a circularly polarized B perturbation (Bx, By) around Bz0 with no
-- velocity perturbation. That is not an eigenmode of either branch, so it
-- excites both. The plane-mean Bx + i*By at the box centre is fitted by
-- two lines A1 exp(-i w1 t) + A2 exp(-i w2 t)
-- (tools/make_verification_report.py).
--
-- This is the coarse member of a pair; ../FINE/main.lua halves h. The
-- scheme is second order, so the error should drop about four times.
-- Measured on 2026-12-16 with the cubic 45^3 box, fitted over the first
-- 10/Omega_ci: whistler 0.6080 (-5.1 %), ion cyclotron 0.3781 (-3.1 %);
-- FINE: 0.6322 (-1.3 %), 0.3873 (-0.8 %); error ratio 3.9 on both.
--
-- Discrete relation of the Standard scheme (derived from the code): the
-- formula above with k replaced by the Yee symbol K = (2/h) sin(kh/2).
-- Faraday and Ampere are Yee differences along z; face_UE in the motional
-- term averages along x and y, not z; UP.x, UP.y and E.x, E.y sit on faces
-- at z = (k+1/2) h, where the ions sit, so the CIC deposit and gather along
-- z have weight one and the Hall term cancels exactly in the ion push.
-- Measured with this 12x12x45 box: omega / omega_d - 1 = +0.0045 %
-- (whistler) and +0.0064 % (ion cyclotron), the same as in FINE, so the
-- remainder is the time step's.
-- Pass: both lines within 0.1 % of omega_d, so the scheme's error cannot
-- grow unnoticed; kh comes from h/d_i of the run (the c_Wpi column of the
-- dumps). FINE adds the convergence order against theory.
--
-- Box: the wave depends on z only. Seven wavelengths along z (45 nodes,
-- h = 2 d_i). Transverse size does not matter: in the 45^3 run every
-- interior cell of a z-plane held the same field as the centre cell at all
-- times (deviation exactly 0). Twelve nodes across keep the run cheap.
-- The absorbing walls at the z ends send a disturbance inward; in the
-- 45^3 run the two-line fit stayed exact (residual 0.0 %) up to
-- 20/Omega_ci and degraded after that. The run is 10/Omega_ci long.
--
-- Derived parameters (n0 = 1e15 cm^-3, mi = mp, B0 = 100 G):
--   d_i = 0.7200848 cm   V_A0 = 689757.08 cm/s   Wci = 957883.13 rad/s
--   k*d_i = 0.5 -> k = 0.6943627 rad/cm   lambda = 9.048852 cm
--   h = 2*d_i, rounded to fit 7 wavelengths in 44 cells: 1.4395902 cm
--   tau = 0.02/Wci = 2.0879374e-08 s (the library default)
--   time_steps = 500 (10/Omega_ci), save_time_steps = 10 (50 samples, 49 per whistler period)
--
-- Run: cd /d <this directory>, then open-pic.exe main.lua

package.path = package.path .. ";../../lib/?.lua;../../../../lib/?.lua"

local verify = require("verification_common")
local cgs = require("cgs")

local nodes_z = 45
local h = 1.4395901571727518
local B0 = 100.0
local n0 = 1.0e15
local mi = cgs.mp
local amp = 1.0e-6

local length_z = (nodes_z - 1) * h
local k = 2.0 * math.pi * 7.0 / length_z   -- 7 wavelengths along z

verify.run({
    case_name = "WHISTLER_DISPERSION_COARSE: h = 2*d_i, k*d_i = 0.5",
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
