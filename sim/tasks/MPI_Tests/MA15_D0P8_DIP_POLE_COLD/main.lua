-- Dedicated MPI regression case: non-uniform (dipole-pole) initial B field.
-- Short variant of sim/tasks/03_DIPOLE/MA15_D0P8_DIP_POLE_COLD for
-- serial-vs-MPI grid equivalence checks; run by tools/Run-MpiTaskGridChecks.ps1.
-- Covers the magnetic_field_shape init path (field gradients from step 0).

package.path = package.path .. ";../../../lib/?.lua"
local cgs = require("cgs")

case_name = "MPI_TEST MA15_D0P8_DIP_POLE_COLD: short dipole-pole grid regression"

backgr_mi   = 1 * cgs.mp
backgr_dens = 1.0e+15
backgr_Z    = 1

backgr_flow_Ma_x = 0.0
backgr_flow_Ma_y = 0.0
backgr_flow_Ma_z = 0.0

-- Cloud expands above the magnetic POLE of a distant dipole; Bz0 is the
-- field at the cloud center, dipole_Bratio the bottom/top amplification.
Bz0                  = 100.0
magnetic_field_shape = "dipole_pole"
dipole_Bratio        = 200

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
