#pragma once

#include "config/config.h"
#include "grid/grid.h"

#include <vector>

namespace PIC {

// Periodic, all-live Pair10 motional Ohm map. The caller supplies physical
// W=Jdep-JAmpere, using the matched adjoint curl for JAmpere. This function
// neither computes curl nor publishes Grid::E. The output has the full grid
// flat layout, a unique N-2 interior tile and zero ghosts. All stencil access
// wraps that interior tile. Input/output alias is allowed; errors leave the
// output vector unchanged.
//
// Tensor ten-point half-grid weights couple each perpendicular face pair.
// Both directions read one cached B/n at their shared physical midpoint,
// reconstructed with ten-point quarter-grid Lagrange weights. Invalid high-
// order density triggers one shared bilinear B/n reconstruction; if that also
// fails the call throws. No tenth-order accuracy is claimed at such fallbacks.
//
// W^T E=0 spatially, up to summation roundoff. With C=P_Y curl(D10), matching
// adjoint Ampere and uniform B,n, omega=alpha*(D10 dot Khat_Y)*(D10 dot beta),
// beta_i=B_i*T10_j*T10_k. This is not an exact arbitrary-B continuum symbol.
void calc_pair10_motional(Grid&                         grid,
                          const Config::Parameters&     params,
                          const std::vector<DblVector>& physical_w,
                          std::vector<DblVector>&       output);

} // namespace PIC
