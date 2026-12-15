#pragma once

#include "config/config.h"
#include "core/solver_workspace.h"
#include "grid/grid.h"

#include <algorithm>
#include <cmath>

namespace PIC {

// Electron closure: resistivity model (Spitzer eta(Te) or the legacy-code-style
// kappa friction) and the electron temperature source terms. The heat
// conduction solver lives separately in core/heat_solver.h.

// The coldest electron temperature the model represents, in kelvin. Not a
// physical constant and not a threshold anyone chose on physical grounds: it is
// the value that keeps a temperature strictly positive where the equations
// divide by it, and it is small enough that a cell holding it carries no
// pressure worth the name.
//
// One number, named once, because every place that has to answer "how cold is
// empty" must give the same answer. Three sites wrote it out as a literal --
// the energy-to-temperature reconstruction at the end of the thermodynamics
// step, the same reconstruction after the density update, and the conduction
// sweep -- and the resistivity guard tested a fourth value a hundred times
// larger, so the model had two different zero temperatures depending on which
// stage was asked (docs/audits/Code_Audit_2026-09-05.md, 3).
inline constexpr double min_electron_temperature = 1.0e-4;

// The kappa closure's density gate (kappa_vacuum_gate; the shape and the choice
// of centre are argued at that parameter in config.h). It lives here, in one
// place, because the closure reaches the ions through two separate channels --
// cell.eta in Ohm's law and the drag of apply_kappa_ion_friction -- whose forces
// cancel in the ion momentum equation. Multiplying them by two factors that
// have drifted apart would leave that cancellation incomplete and every ion
// under a force no friction produces, so both call sites read this.
//
// `ne` is the density as the grid holds it, in the units dens_cutoff is in.
// Returns 1 with the flag off, and with no floor to measure against.
inline double kappa_vacuum_factor(const Config::Parameters& params, double ne)
{
    if (!params.kappa_vacuum_gate || params.dens_cutoff <= 0.0)
        return 1.0;
    const double n0 = params.dens_cutoff;
    return 0.5 * (1.0 - std::tanh((ne - 3.0 * n0) / n0));
}

// Largest resistivity the explicit scheme can carry: the resistive term diffuses
// B with D_m = eta*c^2/4pi, and the explicit update needs D_m*tau/h^2 below about
// 1/6 -- taken here at 0.1. The tau is the step this diffusion is integrated
// with, and that is the field step: the resistive term enters E, and E reaches B
// only through Faraday, which advances by tau/field_substeps.
//
// The expression itself is a member of Parameters, since the startup report and
// the config dump have to predict the same wall this clamps against. The free
// function stays as the name the closures call it by: it is a property of the
// scheme rather than of any one electron model, and it reads as such here.
inline double resistive_stability_ceiling(const Config::Parameters& params)
{
    return params.resistive_stability_ceiling();
}

// The resistivity of the kappa closure, eta = kappa*B_ref/(c*e*ne), with the
// stability ceiling above it and the density gate on top.
//
// It is one function because the closure reaches the ions through two channels
// that must cancel: eta*j through Ohm's law, and the drag nu*(Ue - u) applied to
// the particle, where nu = (q/m)*e*ne*eta identically. Any difference between
// the eta the two sides use is a net force on every ion in the box. The ceiling
// was such a difference: it clipped the electron side in exactly the rarefied
// cells the closure exists for, while the ion side dragged at the full,
// unclipped rate (docs/audits/Code_Audit_2026-09-05.md, 1.3).
//
// `ne` is the density as the grid holds it, already floored by the caller.
inline double kappa_eta(const Config::Parameters& params, double ne)
{
    const double eta = params.kappa_friction * params.kappa_B_ref / (Constants::c() * Constants::e() * ne);
    return std::min(eta, resistive_stability_ceiling(params)) * kappa_vacuum_factor(params, ne);
}

// True when this cell sits at the density floor, or shares a face with a cell
// that does. Three parts of the electron closure act on exactly this set and
// must not disagree about who belongs to it: update_Spitzer_coefficients holds
// these cells at the reference temperature, apply_electron_thermodynamics leaves
// their internal energy alone, and the reconstruction at the end of the step has
// to let the hold stand. When that last one recognised only a cell's own floor
// flag, the neighbours it did not count were rebuilt from energy and the freshly
// updated density and lost the hold inside the same step, so the step ended with
// a temperature that no longer matched the resistivity computed from it
// (docs/audits/Code_Audit_2026-09-05.md, 3). Hence one function rather than a test
// written out at each of the three sites.
//
// Cells on the outer boundary simply have fewer neighbours to look at.
inline bool near_density_floor(const Grid& grid, index_t x, index_t y, index_t z)
{
    if (grid(x, y, z).floored())
        return true;
    if (x > 0 && grid(x - 1, y, z).floored())
        return true;
    if (x < grid.size_x() - 1 && grid(x + 1, y, z).floored())
        return true;
    if (y > 0 && grid(x, y - 1, z).floored())
        return true;
    if (y < grid.size_y() - 1 && grid(x, y + 1, z).floored())
        return true;
    if (z > 0 && grid(x, y, z - 1).floored())
        return true;
    if (z < grid.size_z() - 1 && grid(x, y, z + 1).floored())
        return true;
    return false;
}

// Per-cell resistivity update; fills the binomially smoothed Te in the
// workspace when Spitzer_Te_smooth_passes > 0 (see smooth_te_binomial).
void update_Spitzer_coefficients(Grid& grid, const Config::Parameters& params, SolverWorkspace& workspace);

// Electron internal-energy advection, pressure work, and the resistive heat
// calc_electric_field left in workspace.joule_energy -- which this spends and
// clears rather than forming a current of its own. Advection is unconditional
// for finite-Te runs; cold electrons have no internal energy to transport and
// fall back to the local source terms.
//
// Takes the parameters by non-const reference for one reason only: the two
// energies this stage cannot deliver -- what the temperature floor had to
// invent, and the resistive heat owed to cells it does not visit -- are added
// to their running totals there, the same way calc_electric_field adds to the
// dissipation total. Nothing in the physics reads them back.
void apply_electron_thermodynamics(Grid& grid, Config::Parameters& params, SolverWorkspace& workspace);

// Absorb the result of the separate heat-conduction solve into the energy
// buffer, then reconstruct Te after the ion/quasineutral density update.
void sync_electron_energy_after_conduction(const Grid& grid, const Config::Parameters& params, SolverWorkspace& workspace);
void finalize_electron_temperature_after_density_update(Grid&                     grid,
                                                        const Config::Parameters& params,
                                                        SolverWorkspace&          workspace);

// Fills workspace.te_smooth with binomially smoothed Te (grid.Te untouched).
void smooth_te_binomial(const Grid& grid, SolverWorkspace& workspace, int passes);

} // namespace PIC
