-- main.lua -- LINEAR_MAGNETOSONIC
-- =====================================================================
-- Purpose: measure the frequency of a fast magnetosonic wave travelling
-- across B0 and compare it with omega = k V_A.
--
-- Theory: cold ions, cold massless electrons (the library's electron
-- model), k perpendicular to B0. The Hall term drops out for k_par = 0,
-- and massless electrons put the lower-hybrid frequency at infinity, so
-- the fast wave is dispersionless: omega = k V_A at every k.
--
-- Seed: one travelling wave along +x, B0 along z:
--   dn/n0 = dBz/B0 = amp sin(k x),   dvx = amp V_A sin(k x).
-- Measured: Bz at the centre cell of the mid x-plane, fitted by
-- A sin(omega t) + B cos(omega t) + C (tools/make_verification_report.py).
-- The Standard scheme lowers omega, and its discrete relation (derived
-- from the code, k along x, B0 along z) is
--   (omega_d / k V_A)^2 = sinc^2(kh/2) cos^4(kh/2) + sin^4(kh/2) / (k d_i)^2:
-- sinc^2 from the Yee differences; cos^4 from four averages over half a
-- cell along x, two in face_UE of the motional term and two in the CIC
-- deposit of UP.x onto the x face and gather of E.x from it (the ions sit
-- at cell centres); the last term is the ion's own v x B, which the
-- smoothed ion velocity in Ohm's law no longer cancels. Here omega_d is
-- 3.48 % below k V_A; the run measured 3.46 % below (the same in a 65-node
-- run at amplitude 1e-6).
-- Pass: |omega / omega_d - 1| <= 0.5 %, so this error cannot grow
-- unnoticed. kh comes from h/d_i of the run (the c_Wpi column of the
-- dumps). The report also prints the deviation from k V_A.
--
-- Amplitude: 1e-3. The dumps carry about seven significant digits, so on
-- Bz ~ B0 a 1e-6 wave keeps one digit (measured: the 1e-6 run fitted with
-- a 19 % residual). The nonlinear shift of omega is of order amp.
--
-- Box: eight wavelengths of 16 cells along x (129 nodes). The absorbing
-- walls at the x ends send a disturbance inward at V_A (measured: 22
-- cells in 30 / Omega_ci); it reaches the centre, 64 cells in, after
-- about 80 / Omega_ci. The run is 45 / Omega_ci, two periods. The wave does not depend on y and z, so twelve nodes across
-- are enough (the walls there leave the interior field untouched: see
-- ../WHISTLER_DISPERSION/COARSE/main.lua).
--
-- Derived parameters (n0 = 1e15 cm^-3, mi = mp, B0 = 100 G, h = 1 cm):
--   d_i = 0.7200848 cm   V_A = 689757.08 cm/s   Wci = 957883.13 rad/s
--   lambda = 16 cm, k d_i = 0.283, omega = k V_A = 0.283 Omega_ci,
--   period 22.2 / Omega_ci
--   tau = min(0.05 h / V_A, 0.02 / Wci) = 2.0879374e-08 s
--   time_steps = 2250 (45 / Omega_ci), save_time_steps = 25 (44 per period)
--
-- Run: cd /d <this directory>, then open-pic.exe main.lua

package.path = package.path .. ";../lib/?.lua;../../../lib/?.lua"

local verify = require("verification_common")
local cgs = require("cgs")
local physics = require("verification_physics")

local nodes_x = 129
local h = 1.0
local B0 = 100.0
local n0 = 1.0e15
local mi = cgs.mp
local amp = 1.0e-3
local k = 2.0 * math.pi / (16.0 * h)
local V_A = physics.alfven_speed(B0, n0, mi)

verify.run({
    case_name = "LINEAR_MAGNETOSONIC: fast wave across B0, k d_i = 0.283",
    nodes_x = nodes_x,
    nodes_y = 12,
    nodes_z = 12,
    h = h,
    Bz0 = B0,
    backgr_dens = n0,
    backgr_mi = mi,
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
