-- Dedicated MPI regression case: flowing background (inflow injection path).
-- Short variant of sim/tasks/02_BG_FLOW/MA15_D0P8_UNIF_COLD_BG0P5 for
-- serial-vs-MPI grid equivalence checks; run by tools/Run-MpiTaskGridChecks.ps1.
-- Covers the FlowBackground group boundary and per-rank particle injection.

package.path = package.path .. ";../../../lib/?.lua"
local cgs = require("cgs")

case_name = "MPI_TEST MA15_D0P8_UNIF_COLD_BG0P5: short background-flow grid regression"

backgr_mi   = 1 * cgs.mp
backgr_dens = 1.0e+15
backgr_Z    = 1

-- Background flows in the +x direction at half the Alfven speed;
-- the injection layer at the -x boundary replenishes leaving particles.
backgr_flow_Ma_x = 0.5
backgr_flow_Ma_y = 0.0
backgr_flow_Ma_z = 0.0

Bz0 = 100.0

cloud_mi       = 1 * cgs.mp
cloud_ions_num = 6.0e+18
cloud_Z        = 1
Ma             = 15.0

magnetic_field_alg     = MagneticFieldAlg.FDTD
cold_electrons_enabled = true

cloud_jitter_enabled   = false
backgr_jitter_enabled  = false
pstd_quick_test_steps  = nil

points_on_RL         = 10
h_R0                 = 4.0
break_times          = 0.8
cloud_parts_on_step  = 3
backgr_parts_on_step = 1

require("sim_core").run()

pic_parameters.time_steps = math.min(pic_parameters.time_steps, 2)
pic_parameters.save_time_steps = 1
