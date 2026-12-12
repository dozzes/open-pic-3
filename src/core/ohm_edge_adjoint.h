#pragma once

#include "config/config.h"
#include "core/solver_workspace.h"
#include "grid/grid.h"

namespace PIC {

// The motional term of the two paired Ohm laws. On the independent, live
// interior faces, W = J_deposited - c curl(B)/(4 pi),
// AdjointA2 uses E = -P A^T[(A P W) x B/(e c n_edge)]. The curl is the one the case's Ohm's
// law takes (plain, transversely smoothed or of the filtered copy):
// calc_electric_field leaves it, unscaled, in workspace.ohm_face_current, and
// this function turns that buffer into W. calc_electric_field then adds the
// pressure and resistive terms, as it does for Standard.
// Each edge couples just the two face components perpendicular to that edge;
// A and its transpose use the same edge-selected weights: half weights for
// order 2, cubic [-1,9,9,-1]/16 for order 4 with paired order-2 fallback.
// Consequently sum(W E)=0 for this term
// at this function's return, including variable B, density and held masks.
// Boundary callbacks may subsequently overwrite E and break that identity.
// This is a spatial identity, not a guarantee of full time-discrete energy
// conservation or equivalence to the old particle/field time coupling.
// Optional density splitting uses E=P S A2^T K A2 S P W with
// S_face=1/sqrt(mean cell density), K_edge=B cross/(e c). This preserves
// skew but is experimental at sharp density jumps; it is not a limiter.
// Pair order 2 instead uses an arithmetic mean of the two
// face densities and positive bilinear B weights at their common midpoint.
// Its shared pair coefficient is skew by exchange of the two faces.
// Pair order 4 couples the 16 sources at (+/-h/2,+/-3h/2) in the pair plane
// using tensor cubic weights [-1,9,9,-1]/16. B/n is reconstructed in the
// shared midpoint from native B and cell density with tensor cubic weights.
// The four quarter-point classes are cached, so reversal reads identical q.
// Incomplete cubic support or invalid/nonpositive cubic density selects
// common bilinear B and n at that midpoint, with unchanged source weights.
// A nonpositive bilinear density is rejected only for a coupled live pair.
// Projecting either endpoint out removes the pair in both directions. Thus
// skew survives the boundary/density fallback; fourth-order consistency is
// restricted to smooth positive data where the complete cubic stencil is used.
// The separate opt-in spectral correction requires Pair order 4 and ordinary
// Yee curls. It applies P Q P KPair4 P Q P to the entire physical W, retaining
// that W in workspace.ohm_face_current. Q is real self-adjoint, exact for the
// uniform Hall frequency in |kh|<=2 and smoothly continued to identity above
// |kh|=2.5. Both signs of each reciprocal pair use the same cached coefficient.
// Periodic axes wrap every endpoint and B/n coefficient on the independent
// interior tile; other axes use double-size zero embedding for Q. The second
// Q pass completes and validates before E is committed. Spatial skew remains
// valid with masks, but this spectral variant does not inherit Pair4's order-4
// isolated-transfer accuracy or establish temporal/nonuniform accuracy.
void validate_ohm_edge_adjoint_parameters(const Config::Parameters& params);
void calc_electric_field_edge_adjoint(Grid& grid, const Config::Parameters& params,
                                      SolverWorkspace& workspace);

} // namespace PIC
