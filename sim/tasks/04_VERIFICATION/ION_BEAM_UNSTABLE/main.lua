-- main.lua -- ION_BEAM_UNSTABLE
-- =====================================================================
-- Purpose: measure the growth rate of the cold ion/ion beam instability
-- and compare it with the linear theory of the same hybrid model.
--
-- Plasma: a cold core at rest (density (1-f_b) n) and a cold beam
-- (density f_b n) drifting at V_b along B0. Massless electrons carry the
-- mean ion velocity f_b V_b, so the electron drift enters Ohm's law.
-- Theory: docs/model/ion_beam_instability_derivation.tex, script
-- docs/model/ion_beam_dispersion.py (output ion_beam_dispersion.txt). For
-- V_b = 10 V_A, f_b = 0.05 the fastest mode is |k| d_i = 0.134 with
-- gamma = 0.298 Omega_ci, |omega_r| = 0.40 Omega_ci.
--
-- Box: x along B0 and along the beam. Four wavelengths of the fastest
-- mode, 47 cells per wavelength (h = 1.0 d_i). The wave depends on x
-- only; the transverse size only has to keep the walls' absorbing layer
-- small relative to the live cross-section (12 nodes -> 9 live cells).
-- The core never leaves the box (it is at rest). The beam leaves at +x and
-- is re-injected fresh at -x, so the mode is reset near the inflow end;
-- the beam covers 1/gamma ~ 3.4 Omega_ci^-1 in ~34 d_i, so growth is read
-- from the last wavelength of the box (x > 3 wavelengths).
--
-- Particles: 2x2x2 per cell at start; the injected beam planes carry one
-- particle per cell with the full cell weight (the library's inflow).
--
-- Seed: linearly polarized By = amp*B0*cos(k x), amp = 1e-5. A linear wave
-- holds both circular components, so the seed does not depend on the
-- sign convention. Growth by exp(0.298*30) ~ 8e3 brings dB/B0 to ~0.08
-- at the end: still linear.
--
-- Boundary layers: the library's flow layers write the drifting group's
-- density and velocity (the beam's) into the TOTAL NP and UP. With
-- f_b = 0.05 that is a 20x density drop and a 20x mean-velocity error on
-- every face. The total-moment hooks are redefined below to the full
-- density n and the mean ion velocity f_b V_b; the beam group's own
-- layers keep the beam values, the core's are copied from the interior.
--
-- Pass criterion (tools/make_verification_report.py): the growth rate of
-- the |k| d_i = 0.134 Fourier component of By + iBz over the last
-- wavelength, fitted over Omega_ci t = 5 ... x/V_b (before the fresh beam
-- reaches it), within 5 % of gamma = 0.298 of the growth rate of the
-- linear initial-value solution with the same seed. The seed excites all
-- three roots of the mode, so a fit over a few e-foldings is compared with
-- that solution, not with the fastest root alone. Over the whole box the
-- inflow resets the mode and the growth falls behind from Omega_ci t ~ 3.
--
-- Run: cd /d <this directory>, then open-pic.exe main.lua (about 8 minutes,
-- so the benchmark runner leaves the case out). Report:
--   python tools\make_verification_report.py sim\tasks\04_VERIFICATION
--     --extra ion-beam-unstable=sim\tasks\04_VERIFICATION\ION_BEAM_UNSTABLE

package.path = package.path .. ";../lib/?.lua;../../../lib/?.lua"

local verify = require("verification_common")
local cgs = require("cgs")
local physics = require("verification_physics")

local B0      = 100.0
local n_total = 1.0e15
local fb      = 0.05
local mi      = cgs.mp

local V_A = physics.alfven_speed(B0, n_total, mi)
local Wpi = physics.ion_plasma_frequency(1.0, n_total, mi)
local d_i = cgs.c / Wpi

local Vb   = 10.0 * V_A
local kd   = 0.1337                     -- fastest |k| d_i (ion_beam_instability_derivation.tex)
local k    = kd / d_i
local waves = 4
local nodes_x = 189                     -- 188 cells = 4 wavelengths
local h = waves * 2.0 * math.pi / k / (nodes_x - 1)
local amp = 1.0e-5

local n_beam = fb * n_total
local n_core = (1.0 - fb) * n_total

verify.run({
    case_name = "ION_BEAM_UNSTABLE: cold ion/ion beam, V_b = 10 V_A, f_b = 0.05",
    nodes_x = nodes_x,
    nodes_y = 12,
    nodes_z = 12,
    h = h,
    Bz0 = B0,               -- magnitude only; field_fn puts B0 along x
    backgr_dens = n_beam,   -- "backgr" is the beam: it gets the x-inflow
    backgr_mi = mi,
    backgr_vx = Vb,
    particles_per_cell = { x = 2, y = 2, z = 2 },
    dens_cutoff = 0.1 * n_total,
    -- tau = 0.05 h / V_b = 0.005 / Omega_ci (beam CFL, set by the library);
    -- 6000 steps = 30 / Omega_ci, a dump every 0.5 / Omega_ci.
    time_steps = 6000,
    save_time_steps = 100,
    save_whole_grid = true,      -- the runner reads the whole-grid dump
    save_grid_z_plains = true,

    extra_groups = {
        {
            name = "core",
            density = n_core,
            velocity = DblVector(0.0, 0.0, 0.0),
            charge = 1.0,
            mass = 1.0,
        },
    },

    field_fn = function(cell, x, y, z)
        cell.B.x = B0
        cell.B.y = amp * B0 * math.cos(k * x)
        cell.B.z = 0.0
        cell.E.x = 0.0
        cell.E.y = 0.0
        cell.E.z = 0.0
        cell.NP = n_total
        cell.UP = DblVector(fb * Vb, 0.0, 0.0)
        cell.UE = DblVector(fb * Vb, 0.0, 0.0)
    end,
})

-- Total-moment boundary layers: full density and mean ion velocity.
local function for_flow_layers(fn)
    local sx, sy, sz = pic_grid:size_x() - 1, pic_grid:size_y() - 1, pic_grid:size_z() - 1
    local wx, wyz = backgr_flow_boundary_cells_x, backgr_flow_boundary_cells_yz
    for i = 0, sx do
    for j = 0, sy do
    for kk = 0, sz do
        if i < wx or i > sx - wx or j < wyz or j > sy - wyz or kk < wyz or kk > sz - wyz then
            fn(pic_grid:at(i, j, kk))
        end
    end
    end
    end
end

function on_set_boundary_NP()
    pic_grid:sync_boundary_scalar("NP")
    for_flow_layers(function(cell) cell.NP = n_total end)
end

function on_set_boundary_UP()
    pic_grid:sync_boundary_vector("UP")
    for_flow_layers(function(cell) cell.UP = DblVector(fb * Vb, 0.0, 0.0) end)
end

print("ION_BEAM_UNSTABLE: h/d_i = ", h / d_i, "  k d_i = ", kd,
      "  V_b/V_A = ", Vb / V_A, "  tau*Wci = ", pic_parameters.tau * backgr_Wci)
