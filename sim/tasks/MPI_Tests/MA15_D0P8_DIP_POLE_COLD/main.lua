-- Dedicated MPI regression case: non-uniform (dipole-pole) initial B field.
-- Short variant of sim/tasks/03_DIPOLE/MA15_D0P8_DIP_POLE_COLD for
-- serial-vs-MPI grid equivalence checks; run by tools/Run-MpiTaskGridChecks.ps1.
-- Covers the magnetic_field_shape init path (field gradients from step 0).

package.path = package.path .. ";../../../lib/groups/?.lua;../../../lib/?.lua"
local cgs = require("cgs")

local state = {}

state.case_name = "MPI_TEST MA15_D0P8_DIP_POLE_COLD: short dipole-pole grid regression"
state.magnetic_field = {
    shape  = "dipole_pole",
    B_ref  = 100.0,
    Bratio = 200,
}
state.magnetic_field_alg = MagneticFieldAlg.FDTD
state.electrons = "cold"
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
            Ma            = 15.0,
            Rx            = 0.144014951153299,
            Ry            = 0.144014951153299,
            Rz            = 0.144014951153299,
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

pic_parameters.time_steps = math.min(pic_parameters.time_steps, 2)
pic_parameters.save_time_steps = 1
