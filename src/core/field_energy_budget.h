#pragma once

#include "config/config.h"
#include "grid/grid.h"
#include "core/solver_workspace.h"

#include <vector>
#include <cstdint>

namespace PIC {

// Raw Gaussian-CGS grid norm h^3 sum |B|^2/(8 pi). `all` includes ghosts;
// `interior` uses the common index cube 1..N_a-2 for all three components.
// These explicit discrete norms do not imply a continuum volume quadrature.
struct MagneticEnergy
{
    double all      = 0.0;
    double interior = 0.0;
};
MagneticEnergy measure_magnetic_energy(const Grid& grid);

// All work values are dt*h^3 sum over interior faces, in erg, measured at the
// actual accepted midpoint Ohm stage. This does not recompute any field.
struct FieldOhmWork
{
    double        jcurl                           = 0.0;
    double        jdep                            = 0.0;
    double        ion_na                          = 0.0;
    double        electron_na                     = 0.0;
    double        density_mismatch                = 0.0;
    double        current_identity_residual       = 0.0;
    std::uint64_t normalization_fallback_faces    = 0;
    std::uint64_t nonzero_work_fallback_faces     = 0;
    double        spatial_current                 = 0.0; // dt*h^3 sum (Jdep-Jcurl)*E
    double        spatial_current_before_boundary = 0.0;
    bool          fallback_current_from_deposit   = false;
};

struct FieldEnergyPiece
{
    double         dt = 0.0;
    MagneticEnergy before, before_boundary;
    MagneticEnergy faraday_delta;
    FieldOhmWork   ohm;
    double         work_javg        = 0.0;
    double         boundary_out     = 0.0;
    double         held_correction  = 0.0;
    double         closure_residual = 0.0;
};

// Creates energy_budget_field.csv, refusing an existing output. Serial (one
// MPI rank), cold, nonresistive, unfiltered Yee + MPC only. The production
// caller invokes this once after initial moments/fields have been initialized.
void             energy_field_diagnostics_begin(const Grid& grid, const Config::Parameters& params);
void             energy_field_require_supported(const Grid& grid, const Config::Parameters& params);
FieldOhmWork     measure_field_ohm_work(const Grid& grid, double dt, const SolverWorkspace& workspace);
FieldEnergyPiece energy_field_before_boundary(const Grid&                   grid,
                                              const Config::Parameters&     params,
                                              const std::vector<DblVector>& before_B,
                                              double                        dt,
                                              const FieldOhmWork&           ohm);
void energy_field_after_boundary(const Grid& grid, const Config::Parameters& params, const FieldEnergyPiece& piece);

} // namespace PIC
