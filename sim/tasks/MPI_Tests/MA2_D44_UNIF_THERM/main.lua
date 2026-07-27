-- Dedicated MPI regression case: thermal electrons (Spitzer eta, chi = 0), FDTD.
-- Short variant of sim/tasks/01_BASELINE/MA2_D44_UNIF_THERM for serial-vs-MPI
-- grid equivalence checks; run by tools/Run-MpiTaskGridChecks.ps1.
-- Covers the electron-thermodynamics path (eta(Te), Joule/adiabatic Te update).

package.path = package.path .. ";../../../lib/?.lua"
local cgs = require("cgs")

case_name = "MPI_TEST MA2_D44_UNIF_THERM: short thermal-electron FDTD grid regression"

backgr_mi   = 1 * cgs.mp
backgr_dens = 1.0e+15
backgr_Z    = 1

backgr_flow_Ma_x = 0.0
backgr_flow_Ma_y = 0.0
backgr_flow_Ma_z = 0.0

Bz0 = 100.0

cloud_mi       = 1 * cgs.mp
cloud_ions_num = 6.0e+18
cloud_Z        = 1
Ma             = 2.0

magnetic_field_alg     = MagneticFieldAlg.FDTD

-- Finite Te: physics.lua sets Te = 1 eV and Spitzer resistivity.
cold_electrons_enabled = false

cloud_jitter_enabled   = false
backgr_jitter_enabled  = false
pstd_quick_test_steps  = nil

points_on_RL         = 10
h_R0                 = 4.0
break_times          = 0.8
cloud_parts_on_step  = 3
backgr_parts_on_step = 1

require("sim_core").run()

-- Same closure as the production twin: zero electron heat transport.
pic_parameters.electron_thermal_conductivity = 0.0

pic_parameters.time_steps = math.min(pic_parameters.time_steps, 2)
pic_parameters.save_time_steps = 1
