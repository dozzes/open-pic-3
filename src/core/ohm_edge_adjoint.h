#pragma once

#include "config/config.h"
#include "core/solver_workspace.h"
#include "grid/grid.h"

namespace PIC {

// The motional term of the paired Ohm law, ohm_law = Pair. On the
// independent, live interior faces it forms W = J_deposited - c curl(B)/(4 pi)
// from the curl the case's Ohm's law takes (plain, transversely smoothed or of
// the filtered copy): calc_electric_field leaves that curl, unscaled, in
// workspace.ohm_face_current, and this function turns the buffer into W.
// calc_electric_field then adds the pressure and resistive terms, as it does
// for Standard.
// Each pair of perpendicular live faces shares one coefficient: B bilinear
// (9/16, 3/16, 3/16, 1/16) at their common midpoint over the arithmetic mean
// of the two face densities. With CompatibleQuadratic particles the shared
// weight is instead the deposited mass the two faces have in common
// (core/particle_mass_coupling.h). The optional axial isotropy first averages
// each edge B along its own axis with weights 1/6, 2/3, 1/6. Either way the
// coefficient is the same in both directions of a pair, so sum(W E)=0 for this
// term at this function's return, including variable B, density and held
// masks. Boundary callbacks may subsequently overwrite E and break that
// identity. This is a spatial identity, not a guarantee of full time-discrete
// energy conservation.
void validate_ohm_edge_adjoint_parameters(const Config::Parameters& params);
void calc_electric_field_edge_adjoint(Grid& grid, const Config::Parameters& params, SolverWorkspace& workspace);

} // namespace PIC
