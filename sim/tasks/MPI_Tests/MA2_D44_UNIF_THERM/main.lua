-- Dedicated MPI regression case: thermal electrons (Spitzer eta, chi = 0), FDTD.
-- Short variant of sim/tasks/01_BASELINE/MA2_D44_UNIF_THERM for serial-vs-MPI
-- grid equivalence checks; run by tools/Run-MpiTaskGridChecks.ps1.
-- Covers the electron-thermodynamics path (eta(Te), Joule/adiabatic Te update).

package.path = package.path .. ";../../../lib/groups/?.lua;../../../lib/?.lua"
local cgs = require("cgs")

local state = {}

state.case_name = "MPI_TEST MA2_D44_UNIF_THERM: short thermal-electron FDTD grid regression"
state.magnetic_field = { B0 = { x = 0.0, y = 0.0, z = 100.0 } }
state.magnetic_field_alg = MagneticFieldAlg.FDTD
state.electrons = "thermal"
state.h_over_RL = 0.1
state.pstd_quick_test_steps = nil

state.groups = {
    {
        name           = "cloud",
        role           = "beam",
        mi             = 1 * cgs.mp,
        Z              = 1,
        macro_on_step  = 3,
        macro_packing  = "lattice",
        jitter_enabled = false,
        config         = {
            geometry      = "ellipsoid",
            particles_num = 6.0e+18,
            Ma            = 2.0,
            Rx            = 5.7605980461319595,
            Ry            = 5.7605980461319595,
            Rz            = 5.7605980461319595,
        },
    },
    {
        name           = "backgr",
        role           = "background",
        mi             = 1 * cgs.mp,
        Z              = 1,
        macro_on_step  = 1,
        macro_packing  = "lattice",
        jitter_enabled = false,
        config         = {
            geometry = "uniform_lattice",
            density  = 1.0e+15,
            flow_Ma  = { x = 0.0, y = 0.0, z = 0.0 },
        },
    },
}

-- Tt exists only once the scales are derived, so the duration is stated down
-- here rather than up top with the other settings.
local physics = require("physics")
physics.derive_scales(state)

state.braking_times = 0.8

require("sim_core").run(state)
pic_parameters.electron_thermal_conductivity = 0.0

pic_parameters.time_steps = math.min(pic_parameters.time_steps, 2)
pic_parameters.save_time_steps = 1
